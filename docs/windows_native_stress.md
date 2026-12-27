# Windows paths and file handles

The [Windows tests](../tests/test_windows_native_stress.py) exercise the
native Python extension in a Windows process. Running them under Linux
or WSL skips the module's seven Windows cases.

## Run the checks

Use PowerShell with a Windows Python environment. From a matching source
checkout, set up the [development build](https://github.com/victormar1/rubam/blob/main/CONTRIBUTING.md)
and install NumPy and pytest. To check a published wheel instead, install
it in a fresh environment and run against the test file from outside the
checkout.

```powershell
python -m pip install "rubam[numpy]==0.6.1" pytest
python -I -m pytest -q .\rubam\tests\test_windows_native_stress.py
```

The example assumes the checkout is named `rubam` and the current directory
is its parent. The tests copy the synthetic BAM and its BAI into temporary
directories. Set `TEMP` and `TMP` to a writable directory on the desired
drive before starting Python if the system drive is constrained.

## What is checked

| Case | Assertion |
|---|---|
| Spaces in a directory name | Open the BAM and read indexed depth |
| Directory named `é_ü_中` | Resolve the non-ASCII path and its companion index |
| Forward and backward slashes | Open the same BAM with both spellings |
| Verbatim Win32 path prefix `\\?\` | Open a local absolute path using the prefix |
| Relative paths | Resolve both `./smoke.bam` and `smoke.bam` from the temporary working directory |
| `pathlib.Path` | Pass a path object directly to `AlignmentFile`, `get_depths`, `get_depths_numpy` and `depth_chunks` |
| Close and reopen | Confirm `is_open` changes, reopen the same path and compare reference names across three opens |

The first five cases verify the `chr1` reference, its length of 1,000 bases
and positive coverage somewhere in the first 100 bases. The path-object
case checks the lengths and shapes of the outputs. The final case checks
the handle lifecycle. These cases do not establish support for network
shares, every path longer than 260 characters or all Python path arguments.

## Results and practical limits

All seven cases passed on Windows with CPython 3.11.10 using both the
0.6.0 wheel and the 0.6.1 release build from source. The [integration workflow](../.github/workflows/integration.yaml)
also runs these tests on Windows for Python 3.8–3.13. See the separate
[wheel matrix](wheel_smoke_test.md) for clean installations.

Use a context manager for readers and writers. An independent
[variant query](alpha.md#streaming-indexed-variants) can keep its own handle
after the parent closes. Exhaust the iterator or call `query.close()` before
replacing the file. A successful reopen alone does not prove that another
process can replace the file while a reader is active.
