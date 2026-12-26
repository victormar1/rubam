"""Files that are not on the disk, in `rubam.compat.pysam`: Python objects and servers."""
import base64
import errno
import io
import os
import re
import subprocess
import sys
import threading
from http.server import BaseHTTPRequestHandler, HTTPServer

import pytest

from rubam.compat import pysam
from rubam.compat.pysam import _commands, _http, _remote

READS = 30_000


@pytest.mark.parametrize("kind", ["alignment", "variant", "tabix"])
def test_failed_open_releases_file_with_live_traceback(tmp_path, monkeypatch, kind):
    from rubam.compat.pysam import libchtslib

    path = tmp_path / "input.sam"
    path.write_bytes(b"@HD\tVN:1.6\n")
    opened = []
    handle = libchtslib._pysam.HtsHandle

    def track(*args):
        opened.append(handle(*args))
        return opened[-1]

    monkeypatch.setattr(libchtslib._pysam, "HtsHandle", track)
    with pytest.raises((ValueError, OSError)) as failure:
        if kind == "alignment":
            pysam.AlignmentFile(path)
        elif kind == "variant":
            pysam.VariantFile(path)
        else:
            index = tmp_path / "bad.tbi"
            index.write_bytes(b"broken")
            pysam.TabixFile(path, index=str(index))
    assert failure.value.__traceback__ is not None
    assert len(opened) == 1 and opened[0].closed
    path.unlink()


def test_variant_reopen_after_failure(tmp_path):
    path = tmp_path / "input.vcf"
    path.write_bytes(b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    bad = tmp_path / "not-variants.sam"
    bad.write_bytes(b"@HD\tVN:1.6\n")
    with pysam.VariantFile(path) as variants:
        with pytest.raises(ValueError) as failure:
            variants.open(bad)
        assert failure.value.__traceback__ is not None
        assert variants.closed and variants.index is None
        bad.unlink()
        variants.open(path)
        assert variants.tell() == path.stat().st_size
        assert list(variants) == []


def test_failed_handle_only_closes_the_duplicate(tmp_path, monkeypatch):
    from rubam.compat.pysam import libchtslib

    def reject(name, mode, threads, stream):
        streams.append(stream)
        raise OSError("failed to open")

    streams = []
    monkeypatch.setattr(libchtslib._pysam, "HtsHandle", reject)
    with (tmp_path / "a.sam").open("w+b") as source:
        with pytest.raises((ValueError, OSError)) as failure:
            pysam.AlignmentFile(source)
        assert failure.value.__traceback__ is not None
        assert streams[0].closed and not source.closed


@pytest.fixture(scope="module")
def big(tmp_path_factory):
    """A file of more blocks than what is read before threads start."""
    path = str(tmp_path_factory.mktemp("big") / "big.bam")
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 1 << 20}]}
    with pysam.AlignmentFile(path, "wb", header=header) as out:
        for i in range(READS):
            read = pysam.AlignedSegment(out.header)
            read.query_name = "read%d" % i
            read.query_sequence = "ACGT" * 25
            read.flag, read.reference_id, read.reference_start = 0, 0, i
            read.cigartuples = [(0, 100)]
            out.write(read)
    pysam.index(path)
    return path


class Stream(io.RawIOBase):
    """A file whose reads can be made to fail."""

    def __init__(self, path):
        self.name = path
        self.file = open(path, "rb")
        self.failure = None

    def fileno(self):
        raise io.UnsupportedOperation("fileno")

    def readable(self):
        return True

    def seekable(self):
        return True

    def seek(self, *args):
        return self.file.seek(*args)

    def tell(self):
        return self.file.tell()

    def readinto(self, buf):
        if self.failure is not None:
            raise self.failure
        return self.file.readinto(buf)

    def close(self):
        self.file.close()
        super().close()


@pytest.mark.parametrize("threads", [1, 4])
def test_a_stream_reads_like_a_file(big, threads):
    with pysam.AlignmentFile(big) as file:
        expected = [(r.query_name, r.reference_start) for r in file]
    with open(big, "rb") as source, pysam.AlignmentFile(source, threads=threads) as file:
        assert [(r.query_name, r.reference_start) for r in file] == expected


@pytest.mark.parametrize("kind", ["bam", "sam"])
def test_a_program_ends_without_closing(big, tmp_path, kind):
    path = big
    if kind == "sam":
        path = str(tmp_path / "big.sam")
        pysam.view("-h", "-o", path, big, catch_stdout=False)
    code = """if True:
        import sys
        from rubam.compat import pysam
        file = pysam.AlignmentFile(open(sys.argv[1], "rb"), threads=4)
        for _ in range(5000):
            next(file)
        sys.exit(3)
    """
    for _ in range(3):
        done = subprocess.run([sys.executable, "-c", code, path], capture_output=True, timeout=60)
        assert (done.returncode, done.stderr) == (3, b"")


@pytest.mark.parametrize("threads", [1, 4])
def test_ctrl_c_is_not_a_truncated_file(big, threads):
    source = Stream(big)
    with pysam.AlignmentFile(source, threads=threads) as file:
        next(file)
        source.failure = KeyboardInterrupt()
        with pytest.raises(KeyboardInterrupt):
            for _ in file:
                pass
        source.failure = OSError("broken")
        with pytest.raises(OSError):
            for _ in file:
                pass


class Sink(io.RawIOBase):
    """A file that refuses to be written once, at the given call."""

    def __init__(self, failure, call):
        self.failure, self.calls = failure, call

    def writable(self):
        return True

    def write(self, data):
        self.calls -= 1
        if self.calls == 0:
            raise self.failure
        return len(data)


def test_alignment_close_after_a_pipe_reader_exits():
    class Pipe(io.BytesIO):
        reader_gone = False
        broken = False

        def flush(self):
            if self.reader_gone:
                self.broken = True
                raise BrokenPipeError(errno.EPIPE, "broken pipe")
            super().flush()

    sink = Pipe()
    out = pysam.AlignmentFile(sink, "wh", reference_names=["a"], reference_lengths=[10])
    sink.reader_gone = True
    out.close()
    assert sink.broken


@pytest.mark.parametrize("threads", [1, 4])
@pytest.mark.parametrize("mode", ["wb", "wbu", "w", "wc"])
def test_closing_tells_that_writing_failed(big, mode, threads):
    with pysam.AlignmentFile(big) as source:
        reads = list(source)
        out = pysam.AlignmentFile(Sink(OSError("full"), 2), mode, template=source, threads=threads)
        failed = False
        for read in reads:
            try:
                out.write(read)
            except OSError:
                failed = True
        with pytest.raises(OSError):
            out.close()
        assert failed or mode != "w"


@pytest.mark.parametrize("threads", [1, 4])
@pytest.mark.parametrize("mode", ["wb", "wbu", "w", "wc"])
def test_ctrl_c_while_writing(big, mode, threads):
    with pysam.AlignmentFile(big) as source:
        reads = list(source)
        with pytest.raises(KeyboardInterrupt):
            sink = Sink(KeyboardInterrupt(), 2)
            with pysam.AlignmentFile(sink, mode, template=source, threads=threads) as out:
                for read in reads:
                    out.write(read)


class Busy(io.RawIOBase):
    """A pipe that is not ready."""

    def readable(self):
        return True

    def writable(self):
        return True

    def readinto(self, _buf):
        return None

    def write(self, _data):
        return None


def test_a_pipe_that_is_not_ready():
    with pytest.raises(OSError):
        pysam.AlignmentFile(Busy(), "r")
    header = {"SQ": [{"SN": "chr1", "LN": 1000}]}
    with pytest.raises(OSError):
        with pysam.AlignmentFile(Busy(), "wb", header=header):
            pass


def test_threads_that_share_a_failure(big):
    code = """if True:
        import sys, threading
        from rubam.compat import pysam
        sys.path.insert(0, sys.argv[2])
        from test_compat_streams import Stream
        for _ in range(20):
            source = Stream(sys.argv[1])
            with pysam.AlignmentFile(source, index_filename=sys.argv[1] + ".bai") as file:
                rows = file.fetch("chr1")
                next(rows)
                def run():
                    try:
                        for _ in rows:
                            pass
                    except OSError:
                        pass
                threads = [threading.Thread(target=run) for _ in range(4)]
                source.failure = OSError("broken")
                for thread in threads:
                    thread.start()
                for thread in threads:
                    thread.join()
    """
    here = os.path.dirname(os.path.abspath(__file__))
    subprocess.run([sys.executable, "-c", code, big, here], check=True, timeout=100)


def test_a_stream_that_writes_too_much():
    class Liar(io.RawIOBase):
        name = "liar"

        def fileno(self):
            raise io.UnsupportedOperation("fileno")

        def writable(self):
            return True

        def write(self, data):
            return len(data) + 100

    with pytest.raises(OSError):
        with pysam.AlignmentFile(Liar(), "wb", reference_names=["a"], reference_lengths=[9]):
            pass


class Handler(BaseHTTPRequestHandler):
    protocol_version = "HTTP/1.1"

    def log_message(self, *_args):
        pass

    def do_GET(self):
        server = self.server
        server.seen.append((self.path, self.headers))
        answer = server.answers.pop(0) if server.answers else None
        if answer == "nothing":
            # Until the other side gives up.
            self.connection.settimeout(server.silence)
            try:
                self.connection.recv(1)
                return
            except OSError:
                answer = None
        if answer is not None:
            self.send_response(answer)
            self.send_header("Content-Length", "0")
            self.end_headers()
            return
        if self.path.startswith("/moved"):
            self.send_response(302)
            self.send_header("Location", server.elsewhere + "/data")
            self.send_header("Content-Length", "0")
            self.end_headers()
            return
        if self.path == "/none":
            self.send_response(200)
            self.end_headers()
            self.wfile.write(server.data)
            self.close_connection = True
            return
        given = re.match(r"bytes=(\d+)-", self.headers.get("Range", ""))
        start = int(given.group(1)) if given else 0
        body = server.data[start:]
        self.send_response(206 if given else 200)
        self.send_header("Content-Length", str(len(body)))
        if given:
            size = len(server.data)
            self.send_header("Content-Range", "bytes %d-%d/%d" % (start, size - 1, size))
        self.end_headers()
        self.wfile.write(body[: server.cut])
        self.close_connection = server.cut < len(body)


def serve(port=0):
    server = HTTPServer(("127.0.0.1", port), Handler)
    # Clients that leave early are expected.
    server.handle_error = lambda *_args: None
    server.seen, server.data, server.cut = [], bytes(range(256)) * 4096, 1 << 30
    # Codes of the next answers, or None for the data.
    server.answers, server.silence = [], 30
    server.url = "http://127.0.0.1:%d" % server.server_port
    threading.Thread(target=server.serve_forever, daemon=True).start()
    return server


@pytest.fixture
def servers():
    running = [serve(), serve()]
    running[0].elsewhere = running[1].url
    yield running
    for server in running:
        server.shutdown()
        server.server_close()


@pytest.fixture
def quickly(monkeypatch):
    monkeypatch.setenv("HTS_RETRY_DELAY", "1")


def test_a_broken_connection_is_made_again(servers, quickly):
    server = servers[0]
    server.cut = 300_000
    assert _remote.read_url(server.url + "/data") == server.data
    assert len(server.seen) == 4
    server.cut = 0
    with pytest.raises(OSError, match="before the end"):
        _remote.read_url(server.url + "/data")


@pytest.mark.parametrize("first", [0, 1, 2])
def test_a_server_that_is_busy(servers, quickly, monkeypatch, first):
    server = servers[0]
    server.cut = 300_000
    server.answers = [None] * first + [503, 429]
    assert _remote.read_url(server.url + "/data") == server.data
    assert server.answers == []
    server.answers = [500] * 4
    with pytest.raises(OSError, match="HTTP error 500"):
        _remote.open_url(server.url + "/data")
    monkeypatch.setenv("HTS_RETRY_MAX", "0")
    server.answers = [503, 404]
    with pytest.raises(OSError, match="HTTP error 503"):
        _remote.open_url(server.url + "/data")
    with pytest.raises(FileNotFoundError):
        _remote.open_url(server.url + "/data")


def test_the_wait_is_longer_each_time(servers, monkeypatch, capfd):
    waits = []
    monkeypatch.setattr(_http.time, "sleep", waits.append)
    url = servers[0].url + "/data"
    servers[0].answers = [503] * 3
    _remote.open_url(url).close()
    assert waits == [0.5, 1, 2]
    lines = capfd.readouterr().err.splitlines()
    assert lines == ["[W::libcurl_open] Retrying open (attempt %d/3)" % i for i in (1, 2, 3)]
    monkeypatch.setenv("HTS_RETRY_MAX_DELAY", "800")
    servers[0].answers = [503] * 3
    _remote.open_url(url).close()
    assert waits[3:] == [0.5, 0.8, 0.8]


def test_a_server_that_does_not_answer(servers, monkeypatch):
    server = servers[0]
    monkeypatch.setenv("HTS_RETRY_MAX", "0")
    monkeypatch.setenv("HTS_LOW_SPEED_TIME", "1")
    server.answers = ["nothing"] * 2
    for kind in (pysam.AlignmentFile, pysam.VariantFile):
        with pytest.raises(OSError) as failure:
            kind(server.url + "/data")
        assert failure.value.errno == errno.ETIMEDOUT
    monkeypatch.setenv("HTS_LOW_SPEED_LIMIT", "0")
    server.answers, server.silence = ["nothing"], 1.5
    assert _remote.read_url(server.url + "/data") == server.data


def test_a_server_that_starts_again(servers, monkeypatch):
    monkeypatch.setenv("HTS_RETRY_DELAY", "300")
    old = servers[0]
    old.cut = 300_000
    with _remote.open_url(old.url + "/data") as source:
        start = source.read(1000)
        old.shutdown()
        old.server_close()

        def restart():
            new = serve(old.server_port)
            new.data = old.data
            servers[0] = new

        later = threading.Timer(0.5, restart)
        later.start()
        assert start + source.readall() == old.data
        later.join()


def test_a_copy_is_whole_or_absent(servers, tmp_path, monkeypatch):
    monkeypatch.setenv("HTS_RETRY_MAX", "0")
    servers[0].cut = 300_000
    with pytest.raises(OSError):
        _remote.copy_url(servers[0].url + "/data", str(tmp_path / "copy"))
    assert os.listdir(tmp_path) == []


@pytest.mark.skipif(os.name == "nt", reason="rights of POSIX")
def test_a_copied_file_has_the_usual_rights(servers, tmp_path):
    (tmp_path / "usual").touch()
    _remote.copy_url(servers[0].url + "/data", str(tmp_path / "copy"))
    assert (tmp_path / "copy").stat().st_mode == (tmp_path / "usual").stat().st_mode
    assert sorted(os.listdir(tmp_path)) == ["copy", "usual"]


def test_a_password_is_for_one_server(servers):
    first, second = servers
    address = first.url.replace("://", "://me:p%40ss@")
    assert _remote.read_url(address + "/data") == first.data
    expected = "Basic " + base64.b64encode(b"me:p@ss").decode()
    assert first.seen[-1][1]["Authorization"] == expected
    assert _remote.read_url(address + "/moved") == second.data
    assert first.seen[-1][1]["Authorization"] == expected
    assert second.seen[-1][1]["Authorization"] is None


def test_tokens_are_found_in_files(servers, tmp_path, monkeypatch):
    server = servers[0]
    host = server.url.partition("://")[2]
    token = tmp_path / "token"
    token.write_text("secret\n")
    monkeypatch.setenv("HTS_AUTH_LOCATION", str(token))
    _remote.read_url(server.url + "/data")
    assert server.seen[-1][1]["Authorization"] is None
    allow = "HTS_ALLOW_UNENCRYPTED_AUTHORIZATION_HEADER"
    monkeypatch.setenv(allow, "I understand the risks")
    _remote.read_url(server.url + "/data")
    assert server.seen[-1][1]["Authorization"] == "Bearer secret"
    if os.name != "nt":
        (tmp_path / host).write_text('{"access_token": "other", "expires_in": 3600}')
        monkeypatch.setenv("HTS_AUTH_LOCATION", str(tmp_path / "%h"))
        _remote.read_url(server.url + "/data")
        assert server.seen[-1][1]["Authorization"] == "Bearer other"


def test_a_file_of_unknown_size(servers, big):
    with open(big, "rb") as source:
        servers[0].data = source.read()
    with pysam.AlignmentFile(servers[0].url + "/none") as file:
        assert sum(1 for _ in file) == READS


@pytest.mark.skipif(os.name != "nt", reason="names of Windows")
def test_an_index_stays_in_the_working_folder():
    for name in ("..\\a.bam", "C:a.bam"):
        with pytest.raises(OSError, match="working folder"):
            pysam.libchtslib.find_index("http://127.0.0.1:9/" + name, (".bai",))


def test_programs_are_not_taken_from_the_working_folder(tmp_path, monkeypatch):
    monkeypatch.delenv("RUBAM_SAMTOOLS", raising=False)
    monkeypatch.delenv("RUBAM_BCFTOOLS", raising=False)
    for name in ("samtools", "samtools.exe", "samtools.bat", "vtools", "vtools.exe"):
        (tmp_path / name).write_text("")
        (tmp_path / name).chmod(0o755)
    monkeypatch.chdir(tmp_path)
    for path in ("", ".", os.pathsep):
        monkeypatch.setenv("PATH", path)
        with pytest.raises(pysam.SamtoolsError, match="no samtools in the PATH"):
            _commands._program("samtools", "stats")
    monkeypatch.setenv("PATH", str(tmp_path))
    found = _commands._program("samtools", "stats")
    assert found == str(tmp_path / ("samtools.exe" if os.name == "nt" else "samtools"))
    with pytest.raises(pysam.SamtoolsError, match="no bcftools in the PATH"):
        _commands._program("bcftools", "stats")


@pytest.fixture
def calls(monkeypatch):
    """The arguments given to another program, which is not run."""
    given = []

    def call(argv, stdout=None, **_files):
        given.append(argv[1:])
        call.stdout = stdout and stdout.name
        return call.status

    call.status = 0
    monkeypatch.setattr(_commands, "_program", lambda collection, command: collection)
    monkeypatch.setattr(_commands.subprocess, "call", call)
    given.append(call)
    return given


def test_the_output_is_an_option(calls):
    for args in (("a.vcf",), ("--", "a.vcf")):
        pysam.bcftools.view("-s", "S", *args)
        argv = calls[-1]
        at = argv.index("-o")
        assert argv[:at] + argv[at + 2:] == ["view", "-s", "S", *args]
        assert "--" not in argv[:at]


def test_programs_write_a_dash_to_the_standard_output(calls, tmp_path):
    bam, cram = tmp_path / "a.bam", tmp_path / "a.cram"
    bam.write_bytes(b"\x1f\x8b")
    cram.write_bytes(b"CRAM")
    opened = [("markdup", bam, "-"), ("fixmate", bam, "-"), ("fastq", bam), ("collate", "-O", bam)]
    opened += [("reheader", "h.sam", cram)]
    printed = [("stats", bam), ("consensus", bam), ("reheader", "h.sam", bam)]
    for command, *args in opened + printed:
        command, args = getattr(pysam.samtools, command), [str(arg) for arg in args]
        is_opened = (command, args) in [
            (getattr(pysam.samtools, name), [str(arg) for arg in rest]) for name, *rest in opened
        ]
        command(*args)
        assert (calls[0].stdout is None) is is_opened
        command(*args, catch_stdout=False)
        assert calls[0].stdout == (None if is_opened else os.devnull)
        command(*args, catch_stdout=None)
        assert calls[0].stdout is None
        command(*args, save_stdout=str(tmp_path / "saved"))
        assert calls[0].stdout == str(tmp_path / "saved")
    pysam.samtools.calmd(str(bam), "a.fa")
    assert calls[0].stdout is not None
    pysam.samtools.calmd(str(bam), "a.fa", catch_stdout=False)
    assert calls[0].stdout is None
    pysam.bcftools.roh("a.vcf")
    assert calls[0].stdout is None


def test_the_status_of_a_program(calls):
    for status, expected in ((1, 1), (255, -1), (0xFFFFFFFF, -1)):
        calls[0].status = status
        with pytest.raises(pysam.SamtoolsError, match="returned with error %d:" % expected):
            pysam.bcftools.view("a.vcf")
