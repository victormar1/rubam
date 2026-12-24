"""What reads remote files, with the standard library."""

import base64
import errno
import http.client
import io
import json
import os
import re
import shutil
import socket
import ssl
import time
import urllib.error
import urllib.request
import uuid
from urllib.parse import unquote

from ..._rubam import _pysam
from ._remote import is_url
from ._s3 import S3Object

_ERRORS = {
    401: errno.EPERM, 403: errno.EACCES, 404: errno.ENOENT, 405: errno.EROFS, 407: errno.EPERM,
    408: errno.ETIMEDOUT, 410: errno.ENOENT, 501: errno.ENOSYS, 503: errno.EBUSY,
    504: errno.ETIMEDOUT,
}
# Answers of a server that may do better soon.
_BUSY = (429, 500, 502, 503, 504)
# Below this distance, reading on is faster than a new request.
_SKIP = 1 << 20
# Headers which are only for the server they were made for.
_PRIVATE = ("Authorization", "X-goog-user-project")


class _Passing(OSError):
    """What may work a moment later."""


def _number(error):
    """The `errno` of a failure; that of a delay has none."""
    if isinstance(error, (TimeoutError, socket.timeout)):
        return errno.ETIMEDOUT
    return getattr(error, "errno", None) or errno.EIO


def _setting(name, default):
    given = os.environ.get(name)
    if given is None:
        return default
    number = re.match(r"\s*([-+]?[0-9]+)", given)
    return int(number.group(1)) if number else 0


class _KeepAddress(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, *_args):
        return None


class _KeepSecrets(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, req, *args):
        moved = super().redirect_request(req, *args)
        if moved is not None and (moved.type, moved.host) != (req.type, req.host):
            for name in _PRIVATE:
                moved.headers.pop(name, None)
        return moved


class _Tokens:
    """Access tokens, in the files that HTS_AUTH_LOCATION names."""

    # A token is read again this long before it expires.
    EARLY = 60

    def __init__(self):
        self._known = {}

    def find(self, url):
        location = os.environ.get("HTS_AUTH_LOCATION")
        insists = os.environ.get("HTS_ALLOW_UNENCRYPTED_AUTHORIZATION_HEADER")
        secure = url.startswith("https://") or insists == "I understand the risks"
        if not location or not secure or is_url(location):
            return None
        path = location.replace("%h", re.match(r"[^:]*://([^/]*)", url).group(1))
        token, expiry = self._known.get(path, (None, 0))
        if expiry is not None and time.time() + self.EARLY >= expiry:
            token, expiry = self._known[path] = self._read(path)
        return token

    @staticmethod
    def _read(path):
        try:
            with open(path, encoding="utf-8") as source:
                text = source.read()
        except FileNotFoundError:
            return None, None
        if "{" not in text[:16]:
            return (text.split() or [None])[0], None
        try:
            found = json.loads(text)
            token, expiry = found["access_token"], found.get("expires_in")
            valid = isinstance(token, str) and found.get("token_type", "Bearer") == "Bearer"
            expiry = None if expiry is None else time.time() + max(0, int(expiry))
        except (ValueError, KeyError, TypeError):
            valid = False
        if not valid:
            raise OSError(errno.EACCES, "no access token in this file", path)
        return token, expiry


_tokens = _Tokens()


def _opener(address):
    handlers = [_KeepSecrets if address.follows else _KeepAddress]
    authorities = os.environ.get("CURL_CA_BUNDLE")
    if authorities:
        context = ssl.create_default_context(cafile=authorities)
        handlers.append(urllib.request.HTTPSHandler(context=context))
    return urllib.request.build_opener(*handlers)


class _Address:
    """An URL, or that of an object of Google Cloud Storage."""

    follows = True

    def __init__(self, url):
        self.headers = {}
        if url[:2].lower() == "gs":
            kind, slashes, bucket, path = re.match(r"([^:]*):(/*)([^/?#]*)(.*)", url, re.S).groups()
            scheme = kind[3:] or "https"
            url = f"{scheme}:{slashes}{bucket}.storage-download.googleapis.com{path}"
            token = os.environ.get("GCS_OAUTH_TOKEN")
            if token:
                self.headers["Authorization"] = "Bearer " + token
            project = os.environ.get("GCS_REQUESTER_PAYS_PROJECT")
            if project:
                self.headers["X-Goog-User-Project"] = project
        else:
            given = re.match(r"(https?://)([^/?#@]*)@(.*)", url, re.I | re.S)
            if given:
                # Not a part of the address, but what the server asks for.
                user, _, password = given.group(2).partition(":")
                user = (unquote(user) + ":" + unquote(password)).encode()
                self.headers["Authorization"] = "Basic " + base64.b64encode(user).decode()
                url = given.group(1) + given.group(3)
        self.url = url

    def request(self):
        request = urllib.request.Request(self.url, headers=self.headers)
        if "Authorization" not in self.headers:
            token = _tokens.find(self.url)
            if token:
                request.add_header("Authorization", "Bearer " + token)
        return request

    def moved(self, _error):
        return False


class RemoteFile(io.RawIOBase):
    """A file read by ranges; servers without ranges are read in order."""

    def __init__(self, url):
        self.name = url
        self._address = S3Object(url) if url[:2].lower() == "s3" else _Address(url)
        self._opener = _opener(self._address)
        self._pos = 0
        self._size = None
        self._response = None
        self._at = 0
        self._persist(self._connect, "libcurl_open", "open")

    def _persist(self, action, context, what):
        """Do *action* again, after longer and longer, while the server is out of reach."""
        attempts = _setting("HTS_RETRY_MAX", 3)
        delay = _setting("HTS_RETRY_DELAY", 500)
        longest = _setting("HTS_RETRY_MAX_DELAY", 60000)
        attempt = 0
        while True:
            try:
                return action()
            except _Passing as e:
                self._disconnect()
                if attempt >= attempts:
                    raise OSError(e.errno, e.strerror, self.name) from e.__cause__
            attempt += 1
            message = "Retrying %s (attempt %d/%d)" % (what, attempt, attempts)
            if what != "open":
                message += " at offset %d" % self._pos
            _pysam.warn(context, message)
            time.sleep(max(delay, 0) / 1000)
            delay = min(delay * 2, longest)

    def _connect(self):
        self._disconnect()
        try:
            try:
                response = self._send()
            except urllib.error.HTTPError as e:
                if not self._address.moved(e):
                    raise
                response = self._send()
        except urllib.error.HTTPError as e:
            if e.code == 416 and self._pos:
                return
            other = errno.EINVAL if 400 <= e.code < 500 else errno.EIO
            number = _ERRORS.get(e.code, other)
            kind = _Passing if e.code in _BUSY else OSError
            raise kind(number, "HTTP error %d" % e.code, self.name) from None
        except urllib.error.URLError as e:
            kind, number = OSError, _number(e.reason)
            if isinstance(e.reason, OSError):
                if not isinstance(e.reason, (socket.gaierror, ssl.SSLCertVerificationError)):
                    kind = _Passing
            elif "no host" in str(e.reason):
                number = errno.EINVAL
            raise kind(number, str(e.reason), self.name) from None
        except OSError as e:
            raise _Passing(_number(e), str(e), self.name) from None
        except (ValueError, http.client.InvalidURL) as e:
            raise OSError(errno.EINVAL, str(e), self.name) from None
        except http.client.HTTPException as e:
            reason = str(e) or type(e).__name__
            raise OSError(errno.EIO, "bad answer from the server: " + reason, self.name) from None
        self._response = response
        partial = getattr(response, "status", None) == 206
        self._at = self._pos if partial else 0
        if self._size is None:
            total = re.search(r"/(\d+)$", response.headers.get("Content-Range", ""))
            length = total.group(1) if total else response.headers.get("Content-Length", "")
            if length.strip().isdigit():
                self._size = int(length)

    def _send(self):
        request = self._address.request()
        if self._pos:
            request.add_header("Range", "bytes=%d-" % self._pos)
        patience = _setting("HTS_LOW_SPEED_TIME", 60)
        if patience <= 0 or _setting("HTS_LOW_SPEED_LIMIT", 1) <= 0:
            patience = None
        return self._opener.open(request, timeout=patience)

    def _disconnect(self):
        response, self._response = self._response, None
        if response is not None:
            response.close()

    def readable(self):
        return True

    def seekable(self):
        return True

    def tell(self):
        return self._pos

    def seek(self, offset, whence=io.SEEK_SET):
        if whence == io.SEEK_CUR:
            offset += self._pos
        elif whence == io.SEEK_END:
            if self._size is None:
                raise OSError(29, "size of remote file is unknown", self.name)
            offset += self._size
        if offset < 0:
            raise OSError(22, "negative seek position", self.name)
        self._pos = offset
        return offset

    def readinto(self, buf):
        return self._persist(lambda: self._read(buf), "retry_reconnect", "connection")

    def _read(self, buf):
        if self._size is not None and self._pos >= self._size:
            return 0
        if self._response is None or not 0 <= self._pos - self._at <= _SKIP:
            self._connect()
        if self._response is None:
            return 0
        failure = None
        try:
            size = self._receive(buf)
        except (OSError, http.client.HTTPException) as e:
            size, failure = 0, e
        if size or (self._size is None and failure is None):
            return size
        reason = "the server closed the connection before the end of the file"
        raise _Passing(_number(failure), reason, self.name) from failure

    def _receive(self, buf):
        """Read the answer at the current position. 0 at its end."""
        while self._at < self._pos:
            skipped = self._response.read(min(self._pos - self._at, 1 << 16))
            if not skipped:
                return 0
            self._at += len(skipped)
        data = self._response.read(len(buf))
        buf[: len(data)] = data
        self._at += len(data)
        self._pos += len(data)
        return len(data)

    def close(self):
        self._disconnect()
        super().close()


def copy_url(url, path):
    """Copy a remote file, which only appears at *path* once it is complete."""
    unfinished = "%s.%s" % (os.path.abspath(path), uuid.uuid4().hex)
    with RemoteFile(url) as source:
        # Not with tempfile, whose files are only for their owner.
        with open(unfinished, "xb") as target:
            try:
                shutil.copyfileobj(source, target)
                target.close()
                os.replace(unfinished, path)
            except BaseException:
                target.close()
                os.unlink(unfinished)
                raise
