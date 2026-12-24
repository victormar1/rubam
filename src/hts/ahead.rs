//! Results that other threads compute before they are asked for.

use std::{
    collections::VecDeque,
    io,
    sync::{
        atomic::{AtomicBool, Ordering},
        mpsc::{sync_channel, Receiver},
        Arc,
    },
    thread::JoinHandle,
};

/// A source whose pieces are worked on by other threads.
pub trait Pieces: Send + 'static {
    type Output: Send + 'static;

    /// Reads a piece and gives it to a thread, which sends its result. `None`
    /// at the end.
    fn next(&mut self) -> Option<Receiver<Self::Output>>;

    /// Whether reading never waits for another program.
    fn seekable(&mut self) -> bool;
}

enum Reading<P: Pieces> {
    /// By a thread, up to a last `None`.
    Thread {
        results: Receiver<Option<Receiver<P::Output>>>,
        stop: Arc<AtomicBool>,
        thread: JoinHandle<P>,
    },
    /// By the one who asks for the results.
    Here {
        pieces: P,
        results: VecDeque<Receiver<P::Output>>,
        limit: usize,
    },
}

/// The results of a source, in its order.
pub struct Ahead<P: Pieces> {
    reading: Reading<P>,
    ended: bool,
    pub seekable: bool,
}

fn failed<E>(_: E) -> io::Error {
    io::Error::other("a reading thread failed")
}

impl<P: Pieces> Ahead<P> {
    /// Keeps up to `limit` results in advance. If `here`, no other thread than
    /// the one that asks for them reads the source.
    pub fn start(mut pieces: P, limit: usize, here: bool) -> Self {
        let seekable = pieces.seekable();
        let reading = if here {
            Reading::Here {
                pieces,
                results: VecDeque::with_capacity(limit),
                limit,
            }
        } else {
            let (sender, results) = sync_channel(limit);
            let stop = Arc::new(AtomicBool::new(false));
            let stopped = stop.clone();
            let thread = std::thread::spawn(move || {
                while !stopped.load(Ordering::Relaxed) {
                    let piece = pieces.next();
                    let ended = piece.is_none();
                    if sender.send(piece).is_err() || ended {
                        break;
                    }
                }
                pieces
            });
            Reading::Thread {
                results,
                stop,
                thread,
            }
        };
        Self {
            reading,
            ended: false,
            seekable: seekable || here,
        }
    }

    /// The next result, or `None` at the end.
    pub fn next(&mut self) -> io::Result<Option<P::Output>> {
        if self.ended {
            return Ok(None);
        }
        let result = match &mut self.reading {
            Reading::Thread { results, .. } => results.recv().map_err(failed)?,
            Reading::Here {
                pieces,
                results,
                limit,
            } => {
                while results.len() < *limit {
                    let Some(piece) = pieces.next() else {
                        break;
                    };
                    results.push_back(piece);
                }
                results.pop_front()
            }
        };
        self.ended = result.is_none();
        result.map(|r| r.recv().map_err(failed)).transpose()
    }

    /// The source, somewhere after the last result that was given.
    pub fn finish(self) -> io::Result<P> {
        match self.reading {
            Reading::Thread {
                results,
                stop,
                thread,
            } => {
                stop.store(true, Ordering::Relaxed);
                drop(results);
                thread.join().map_err(failed)
            }
            Reading::Here { pieces, .. } => Ok(pieces),
        }
    }
}
