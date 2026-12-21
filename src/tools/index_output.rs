//! Write a complete sidecar beside its destination before exposing it.
use std::fs::File;
use std::io;
use std::path::Path;

pub(super) fn check(input: &Path, target: &Path) -> io::Result<bool> {
    let exists = target.try_exists()?;
    if exists && same_file::is_same_file(input, target)? {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "index aliases input",
        ));
    }
    Ok(exists)
}

pub(super) fn write(
    input: &Path,
    target: &Path,
    replace: bool,
    encode: impl FnOnce(&mut File) -> io::Result<()>,
) -> io::Result<()> {
    check(input, target)?;
    let dir = target
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    let mut tmp = tempfile::NamedTempFile::new_in(dir)?;
    encode(tmp.as_file_mut())?;
    tmp.as_file().sync_all()?;
    if replace {
        tmp.persist(target)?;
    } else {
        tmp.persist_noclobber(target)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    #[test]
    fn failed_encoder_leaves_existing_index_and_no_partial_files() -> io::Result<()> {
        let dir = tempfile::tempdir()?;
        let data = dir.path().join("input");
        let index = dir.path().join("input.bai");
        std::fs::write(&data, b"source")?;
        std::fs::write(&index, b"previous")?;
        let result = write(&data, &index, true, |out| {
            out.write_all(b"partial")?;
            Err(io::Error::other("simulated disk full"))
        });
        assert!(result.is_err());
        assert_eq!(std::fs::read(&index)?, b"previous");
        assert!(write(&data, &index, false, |out| out.write_all(b"new")).is_err());
        assert_eq!(std::fs::read(&index)?, b"previous");
        assert_eq!(dir.path().read_dir()?.count(), 2);
        Ok(())
    }
}
