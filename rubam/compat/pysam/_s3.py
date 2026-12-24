"""Objects of S3, found and signed with the settings htslib reads."""

import hashlib
import hmac
import os
import re
import time
from urllib.parse import quote, unquote
from urllib.request import Request

_AMAZON = "s3.amazonaws.com"
_EMPTY = hashlib.sha256().hexdigest()


def _settings(path, section, names):
    """Settings of a section; those before the first one belong to all."""
    found = {}
    active = True
    try:
        with open(os.path.expanduser(path), encoding="utf-8", errors="replace") as lines:
            for line in lines:
                title = re.match(r"\[(.*?)\]", line)
                if title:
                    active = title.group(1) == section
                    continue
                key, separator, value = re.match(r"([^:=\n]*)([:=]?)(.*)", line).groups()
                if active and separator and key.strip() in names and value.strip():
                    found[names[key.strip()]] = value.strip()
    except OSError:
        pass
    return found


def _is_host_label(bucket, secure):
    """Whether a bucket can be a part of the name of its host."""
    pattern = r"[a-z0-9-]+" if secure else r"[a-z0-9-]+(\.[a-z0-9-]+)*"
    return (3 <= len(bucket) <= 63 and not bucket.isdigit()
            and all(part[0] != "-" != part[-1] for part in bucket.split(".") if part)
            and re.fullmatch(pattern, bucket) is not None)


class S3Object:
    """An URL like ``s3[+SCHEME]://[ID[:SECRET[:TOKEN]]@]BUCKET/PATH``."""

    follows = False

    def __init__(self, url):
        kind, _, rest = url.partition(":")
        self.scheme = kind[3:].lower() or "https"
        user, at, place = re.match(r"([^/?#@]*)(@?)(.*)", rest.lstrip("/"), re.S).groups()
        if at:
            user = [unquote(part) for part in user.split(":", 2)]
            self.profile = user[0] if len(user) == 1 else ""
            found = dict(zip(("id", "secret", "token"), user)) if len(user) > 1 else {}
            style = ""
        else:
            place = user + place
            get = os.environ.get
            self.profile = get("AWS_DEFAULT_PROFILE") or get("AWS_PROFILE") or "default"
            found = {
                "id": get("AWS_ACCESS_KEY_ID"), "secret": get("AWS_SECRET_ACCESS_KEY"),
                "token": get("AWS_SESSION_TOKEN"), "region": get("AWS_DEFAULT_REGION"),
                "host": get("HTS_S3_HOST"),
            }
            style = get("HTS_S3_ADDRESS_STYLE", "").lower()
        if not found.get("id"):
            found.update(self._stored())
            style = found.get("style", style)
        if not found.get("id"):
            found.update(_settings(os.environ.get("HTS_S3_S3CFG", "~/.s3cfg"), self.profile, {
                "access_key": "id", "secret_key": "secret", "access_token": "token",
                "host_base": "host", "bucket_location": "region", "host_bucket": "hosts",
            }))
            if "hosts" in found:
                style = "" if "%(bucket)s" in found["hosts"] else "path"
        if not found.get("id"):
            try:
                with open(os.path.expanduser("~/.awssecret"), encoding="utf-8") as source:
                    found.update(zip(("id", "secret"), source.read().split()))
            except OSError:
                pass
        self.found = found

        bucket, path, query = re.match(r"([^/?#]*)([^?]*)\??(.*)", place, re.S).groups()
        self.bucket = bucket
        self.query = query
        if not re.fullmatch(r"(?:[\w.~/-]|%[0-9A-Fa-f]{2})*", path, re.A):
            path = quote(path, safe="/~")
        self.in_host = style == "virtual" or (
            style != "path" and _is_host_label(bucket, self.scheme == "https"))
        self.path = path if self.in_host else "/" + bucket + path
        host = found.get("host") or _AMAZON
        region = found.get("region")
        if region and host == _AMAZON and not self.in_host:
            host = "s3.%s.amazonaws.com" % region
        self.region = region or "us-east-1"
        self.host = bucket + "." + host if self.in_host else host

    def _stored(self):
        path = os.environ.get("AWS_SHARED_CREDENTIALS_FILE", "~/.aws/credentials")
        return _settings(path, self.profile, {
            "aws_access_key_id": "id", "aws_secret_access_key": "secret",
            "aws_session_token": "token", "region": "region", "addressing_style": "style",
            "expiry_time": "expiry",
        })

    def request(self):
        if self.found.get("expiry"):
            # The file is kept up to date by another program.
            self.found.update(self._stored())
        address = "%s://%s%s" % (self.scheme, self.host, self.path)
        request = Request(address + ("?" + self.query if self.query else ""))
        now = time.strftime("%Y%m%dT%H%M%SZ", time.gmtime())
        signed = {"host": self.host, "x-amz-content-sha256": _EMPTY, "x-amz-date": now}
        if self.found.get("token"):
            signed["x-amz-security-token"] = self.found["token"]
        for name, value in signed.items():
            if name != "host":
                request.add_header(name, value)
        if self.found.get("id") and self.found.get("secret"):
            request.add_header("Authorization", self._sign(signed, now))
        return request

    def _sign(self, signed, now):
        """Signature of the version 4 of AWS."""
        names = ";".join(signed)
        query = sorted(part if "=" in part else part + "=" for part in self.query.split("&") if part)
        lines = ["GET", self.path, "&".join(query)]
        lines += ["%s:%s" % header for header in signed.items()]
        lines += ["", names, _EMPTY]
        scope = "/".join((now[:8], self.region, "s3", "aws4_request"))
        digest = hashlib.sha256("\n".join(lines).encode()).hexdigest()
        key = ("AWS4" + self.found["secret"]).encode()
        for part in scope.split("/") + ["\n".join(("AWS4-HMAC-SHA256", now, scope, digest))]:
            key = hmac.new(key, part.encode(), hashlib.sha256).digest()
        return "AWS4-HMAC-SHA256 Credential=%s/%s,SignedHeaders=%s,Signature=%s" % (
            self.found["id"], scope, names, key.hex())

    def moved(self, error):
        """Whether an answer tells that the object is in another region."""
        if error.code in (301, 307):
            region = error.headers.get("x-amz-bucket-region")
            if not region or "amazonaws.com" not in self.host:
                return False
            self.host = "s3.%s.amazonaws.com" % region
            if self.in_host:
                self.host = self.bucket + "." + self.host
        elif error.code == 400:
            region = re.search(rb"<Region>(.*?)</Region>", error.read(1 << 16))
            region = region and region.group(1).decode()
        else:
            return False
        if not region or region == self.region:
            return False
        self.region = region
        return True
