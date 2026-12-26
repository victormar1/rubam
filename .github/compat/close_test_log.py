"""On Windows, release only the FileHandlers added by upstream TestLogging."""
import logging
from pathlib import Path
import pytest


@pytest.hookimpl(hookwrapper=True)
def pytest_runtest_call(item):
    if item.nodeid.startswith("AlignmentFile_test.py::TestLogging::"):
        logger = logging.getLogger("franklin")
        existing = tuple(logger.handlers)
        target = Path("log.txt").resolve()
        try:
            yield
        finally:
            for handler in list(logger.handlers):
                if (handler not in existing and isinstance(handler, logging.FileHandler)
                        and Path(handler.baseFilename).resolve() == target):
                    logger.removeHandler(handler)
                    handler.close()
    else:
        yield
