"""Remote files. What reads them is only loaded for the first one."""

import os
import re

_REMOTE = re.compile(r"(https?|ftp|(s3|gs)(\+https?)?):", re.I)


def is_url(name):
    return _REMOTE.match(os.fsdecode(name)) is not None


def open_url(url):
    from ._http import RemoteFile

    return RemoteFile(os.fsdecode(url))


def read_url(url):
    with open_url(url) as source:
        return source.readall()


def copy_url(url, path):
    from ._http import copy_url

    copy_url(url, path)
