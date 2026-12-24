//! Help of the commands, as samtools prints it.

pub(super) fn of(command: &str) -> Option<&'static str> {
    Some(match command {
        "cat" => include_str!("usage/cat.txt"),
        "depth" => include_str!("usage/depth.txt"),
        "faidx" => include_str!("usage/faidx.txt"),
        "flagstat" => include_str!("usage/flagstat.txt"),
        "fqidx" => include_str!("usage/fqidx.txt"),
        "head" => include_str!("usage/head.txt"),
        "idxstats" => include_str!("usage/idxstats.txt"),
        "index" => include_str!("usage/index.txt"),
        "merge" => include_str!("usage/merge.txt"),
        "mpileup" => include_str!("usage/mpileup.txt"),
        "quickcheck" => include_str!("usage/quickcheck.txt"),
        "sort" => include_str!("usage/sort.txt"),
        "view" => include_str!("usage/view.txt"),
        "view --help" => include_str!("usage/view_long.txt"),
        _ => return None,
    })
}
