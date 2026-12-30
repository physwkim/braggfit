//! The only place that turns a number of threads asked for into threads: 0 asks for one on each
//! processor, and more than that are never started.

use std::panic::resume_unwind;
use std::sync::OnceLock;
use std::sync::atomic::{AtomicUsize, Ordering};

/// What `work` gives on each of the threads, which are no more than the `jobs`. The caller's is
/// one of them.
pub fn on<T: Send>(threads: usize, jobs: usize, work: impl Fn() -> T + Sync) -> Vec<T> {
    let processors = std::thread::available_parallelism().map_or(1, usize::from);
    let asked = match threads {
        0 => processors,
        threads => threads.min(processors),
    };
    if jobs == 0 {
        return Vec::new();
    }
    std::thread::scope(|scope| {
        let others: Vec<_> = (1..asked.min(jobs)).map(|_| scope.spawn(&work)).collect();
        let mut all = vec![work()];
        let others = others.into_iter().map(|own| own.join());
        all.extend(others.map(|own| own.unwrap_or_else(|panic| resume_unwind(panic))));
        all
    })
}

/// The values of `one` from 0 to `n`, in order, which the threads calculate `block` at a time.
pub fn each<T: Send + Sync>(
    threads: usize,
    n: usize,
    block: usize,
    one: impl Fn(usize) -> T + Sync,
) -> Vec<T> {
    let blocks: Vec<OnceLock<Vec<T>>> = (0..n.div_ceil(block)).map(|_| OnceLock::new()).collect();
    let next = AtomicUsize::new(0);
    on(threads, blocks.len(), || {
        while let Some((at, own)) = {
            let at = next.fetch_add(1, Ordering::Relaxed);
            blocks.get(at).map(|own| (at, own))
        } {
            own.get_or_init(|| (at * block..n.min((at + 1) * block)).map(&one).collect());
        }
    });
    (blocks.into_iter())
        .flat_map(|own| own.into_inner().expect("every block was taken"))
        .collect()
}

#[cfg(test)]
mod tests {
    use std::collections::HashSet;

    use super::{each, on};

    #[test]
    fn no_more_threads_than_processors_or_jobs_are_started() {
        let processors = std::thread::available_parallelism().map_or(1, usize::from);
        let started = |threads, jobs| {
            let used = on(threads, jobs, || std::thread::current().id());
            assert_eq!(used.iter().collect::<HashSet<_>>().len(), used.len());
            used.len()
        };
        assert_eq!(started(1000 * processors, usize::MAX), processors);
        assert_eq!(started(0, usize::MAX), processors);
        assert_eq!(started(1, usize::MAX), 1);
        assert_eq!(started(1000 * processors, 1), 1);
        assert_eq!(started(0, 0), 0);
    }

    #[test]
    fn no_more_threads_than_allowed_work_and_the_order_stays() {
        let own = std::thread::current().id();
        for threads in [1, 3] {
            let made = each(threads, 1000, 7, |i| (i, std::thread::current().id()));
            assert!(made.iter().map(|(i, _)| *i).eq(0..1000));
            let used: HashSet<_> = made.iter().map(|(_, id)| *id).collect();
            assert!(used.len() <= threads);
            assert!(threads > 1 || used.contains(&own));
        }
        assert!(each(2, 0, 7, |i| i).is_empty());
    }
}
