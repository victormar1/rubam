//! Messages on standard error, with the levels and the layout of htslib.

use std::sync::atomic::{AtomicI32, Ordering};

pub const ERROR: i32 = 1;
pub const WARNING: i32 = 3;
pub const DEBUG: i32 = 5;

static LEVEL: AtomicI32 = AtomicI32::new(WARNING);

pub fn level() -> i32 {
    LEVEL.load(Ordering::Relaxed)
}

/// Sets the level and returns the previous one.
pub fn set_level(level: i32) -> i32 {
    LEVEL.swap(level, Ordering::Relaxed)
}

pub fn write(severity: i32, context: &str, message: std::fmt::Arguments<'_>) {
    // As unsigned numbers: a negative level shows everything.
    if severity as u32 > level() as u32 {
        return;
    }
    let tag = match severity {
        ERROR => 'E',
        WARNING => 'W',
        4 => 'I',
        DEBUG => 'D',
        _ => 'T',
    };
    // One write, so that messages of several threads are not mixed. A closed
    // standard error must not stop the program.
    let text = format!("[{tag}::{context}] {message}\n");
    let _ = std::io::Write::write_all(&mut std::io::stderr(), text.as_bytes());
}

/// What C calls the error, on every system. `None` if it does not come from the
/// system.
pub fn strerror(error: &std::io::Error) -> Option<String> {
    use std::io::ErrorKind as K;
    let message = match error.kind() {
        K::NotFound => "No such file or directory",
        K::PermissionDenied => "Permission denied",
        K::AlreadyExists => "File exists",
        K::NotADirectory => "Not a directory",
        K::IsADirectory => "Is a directory",
        K::StorageFull => "No space left on device",
        K::BrokenPipe => "Broken pipe",
        _ => {
            error.raw_os_error()?;
            let text = error.to_string();
            return Some(text.split(" (os error").next().unwrap_or(&text).to_owned());
        }
    };
    Some(message.to_owned())
}

macro_rules! warning {
    ($context:expr, $($arg:tt)*) => {
        $crate::hts::log::write($crate::hts::log::WARNING, $context, format_args!($($arg)*))
    };
}
macro_rules! error {
    ($context:expr, $($arg:tt)*) => {
        $crate::hts::log::write($crate::hts::log::ERROR, $context, format_args!($($arg)*))
    };
}
pub(crate) use {error, warning};
