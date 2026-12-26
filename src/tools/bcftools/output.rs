//! Stage regular files beside their destination. Streams must retain their
//! original descriptor and offset, even when redirected to a regular file.
use super::io::OutputFormat;

use crate::common;
use noodles::bgzf;
use std::{
    fs::{self, File},
    io::{self, BufWriter, Write},
    path::{Path, PathBuf},
};

pub(crate) type Check<'a> = dyn FnMut() -> io::Result<()> + 'a;

pub(crate) enum Destination {
    #[cfg(feature = "python")]
    Stdout,
    Regular(PathBuf, Option<fs::Metadata>),
    Stream(PathBuf),
    #[cfg(unix)]
    Descriptor(File),
}

fn parent(path: &Path) -> &Path {
    path.parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."))
}

impl Destination {
    pub(crate) fn prepare(input: &str, output: &Path) -> io::Result<Self> {
        common::check_alias(input, output)?;
        let mut path = output.to_owned();
        // Follow final symlinks even when their target has yet to be created.
        for _ in 0..40 {
            #[cfg(unix)]
            {
                use std::os::fd::AsFd;
                let fd = match path.to_str() {
                    Some("/dev/stdout" | "/dev/fd/1" | "/proc/self/fd/1") => {
                        Some(io::stdout().as_fd().try_clone_to_owned()?)
                    }
                    Some("/dev/stderr" | "/dev/fd/2" | "/proc/self/fd/2") => {
                        Some(io::stderr().as_fd().try_clone_to_owned()?)
                    }
                    _ => None,
                };
                if let Some(fd) = fd {
                    return Ok(Self::Descriptor(fd.into()));
                }
            }
            #[cfg(windows)]
            if path
                .file_name()
                .is_some_and(|s| s.eq_ignore_ascii_case("nul"))
            {
                return Ok(Self::Stream(path));
            }

            let meta = match fs::symlink_metadata(&path) {
                Ok(meta) => meta,
                Err(e) if e.kind() == io::ErrorKind::NotFound => {
                    if !fs::metadata(parent(&path))?.is_dir() {
                        return Err(io::ErrorKind::NotADirectory.into());
                    }
                    return Ok(Self::Regular(path, None));
                }
                Err(e) => return Err(e),
            };
            if meta.is_symlink() {
                path = parent(&path).join(fs::read_link(&path)?);
                continue;
            }
            if meta.is_file() {
                File::options().write(true).open(&path)?;
                return Ok(Self::Regular(path, Some(meta)));
            }
            #[cfg(unix)]
            {
                use std::os::unix::fs::FileTypeExt;
                let kind = meta.file_type();
                if kind.is_fifo() || kind.is_char_device() {
                    return Ok(Self::Stream(path));
                }
            }
            return Err(io::Error::other("unsupported variant destination"));
        }
        Err(io::Error::other("too many links in variant destination"))
    }

    pub(super) fn spill_parent<'a>(&'a self, input: &'a str) -> &'a Path {
        match self {
            Self::Regular(path, _) => parent(path),
            _ => parent(Path::new(input)),
        }
    }

    pub(crate) fn publish(
        self,
        input: &str,
        format: OutputFormat,
        check: &mut Check<'_>,
        write: impl FnOnce(&mut dyn Write, &mut Check<'_>) -> io::Result<()>,
    ) -> io::Result<()> {
        check()?;
        let emit = |out: &mut dyn Write, check: &mut Check<'_>| {
            let mut buf = BufWriter::new(out);
            if format == OutputFormat::Vcf {
                write(&mut buf, check)?;
            } else {
                let mut compressed = bgzf::io::Writer::new(&mut buf);
                write(&mut compressed, check)?;
                compressed.finish()?;
            }
            buf.flush()
        };
        let (target, prior) = match self {
            #[cfg(feature = "python")]
            Self::Stdout => return emit(&mut io::stdout().lock(), check),
            #[cfg(unix)]
            Self::Descriptor(mut file) => return emit(&mut file, check),
            Self::Stream(path) => return emit(&mut File::options().write(true).open(path)?, check),
            Self::Regular(path, prior) => (path, prior),
        };

        // Never truncate an old result if a lock prevents replacement.
        let mut tmp = common::staged(&target)?;
        #[cfg(unix)]
        if let Some(meta) = &prior {
            tmp.as_file().set_permissions(meta.permissions())?;
        }
        emit(tmp.as_file_mut(), check)?;
        tmp.as_file().sync_all()?;
        check()?;
        if prior.is_some() {
            common::check_alias(input, &target)?;
            if !fs::symlink_metadata(&target)?.is_file() {
                return Err(io::Error::other("variant destination changed"));
            }
            tmp.persist(target).map_err(|e| e.error)?;
        } else {
            // Use an atomic no-replace rename where supported. Fail safely
            // if the filesystem has neither this operation nor hard links.
            tmp.persist_noclobber(target).map_err(|e| e.error)?;
        }
        Ok(())
    }
}
