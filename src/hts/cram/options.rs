//! Format options, given as `key=value`.

use crate::hts::tbx::parse_integer;

/// Compression that goes with a profile.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Profile {
    Fast,
    Normal,
    Small,
    Archive,
}

/// Whether references are written in the file.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Embed {
    /// Only if they are missing: they are then made from the reads.
    Auto,
    No,
    Given,
    /// Made from the reads.
    Consensus,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Options {
    /// FASTA file of the references.
    pub reference: Option<String>,
    /// Start of the names of the reads that have none.
    pub prefix: Vec<u8>,
    /// Whether MD and NM are computed.
    pub decode_md: bool,
    pub ignore_md5: bool,
    /// The only fields to read, one bit each, if they are not all wanted.
    pub fields: Option<u32>,
    pub version: (u8, u8),
    /// As it is given. Formats do not have the same ones.
    pub level: Option<i64>,
    /// Threads for this file only. They change nothing but its speed.
    pub threads: Option<i64>,
    pub profile: Profile,
    pub seqs_per_slice: usize,
    pub bases_per_slice: Option<usize>,
    pub slices_per_container: usize,
    /// None lets the writer choose.
    pub multi_ref: Option<bool>,
    pub embed_ref: Embed,
    pub no_ref: bool,
    pub lossy_names: bool,
    pub store_md: bool,
    pub store_nm: bool,
    /// Expression that the records to read verify.
    pub filter: Option<String>,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            reference: None,
            prefix: Vec::new(),
            decode_md: true,
            ignore_md5: false,
            fields: None,
            version: (3, 1),
            level: None,
            threads: None,
            profile: Profile::Normal,
            seqs_per_slice: 10_000,
            bases_per_slice: None,
            slices_per_container: 1,
            multi_ref: None,
            embed_ref: Embed::Auto,
            no_ref: false,
            lossy_names: false,
            store_md: false,
            store_nm: false,
            filter: None,
        }
    }
}

/// Options that do not change what is read or written here.
const IGNORED: &[&str] = &[
    "verbosity",
    "pos_delta",
    "use_bzip2",
    "use_rans",
    "use_lzma",
    "use_tok",
    "use_fqz",
    "use_arith",
    "cache_size",
    "block_size",
    "fastq_aux",
    "fastq_barcode",
    "fastq_rnum",
    "fastq_casava",
    "fastq_name2",
    "fastq_umi",
    "fastq_umi_regex",
];

/// Why an option was not set.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Refusal {
    UnknownKey,
    BadValue,
}

/// The integer at the start of a text, 0 if none.
fn integer(text: &str) -> i64 {
    let text = text.trim_start();
    let size = text
        .bytes()
        .enumerate()
        .take_while(|&(i, c)| c.is_ascii_digit() || i == 0 && matches!(c, b'-' | b'+'))
        .count();
    text[..size].parse().unwrap_or(0)
}

impl Options {
    /// Sets an option. Keys are all in small or all in capital letters, and a key
    /// alone is set to 1.
    pub fn set(&mut self, option: &str) -> Result<(), Refusal> {
        let (name, value) = option.split_once('=').unwrap_or((option, "1"));
        let key = name.to_ascii_lowercase();
        if name != key && name != key.to_ascii_uppercase() {
            return Err(Refusal::UnknownKey);
        }
        let number = integer(value);
        let on = number != 0;
        let count = usize::try_from(number).unwrap_or(0).max(1);
        match &key[..] {
            "decode_md" => self.decode_md = on,
            "ignore_md5" => self.ignore_md5 = on,
            "required_fields" => {
                let fields = parse_integer(value.as_bytes(), 0).0 as i32;
                self.fields = (fields != i32::MAX).then_some(fields as u32);
            }
            "reference" => self.reference = Some(value.to_string()),
            "name_prefix" => self.prefix = value.as_bytes().to_vec(),
            "seqs_per_slice" => self.seqs_per_slice = count,
            "bases_per_slice" => self.bases_per_slice = Some(count),
            "slices_per_container" => self.slices_per_container = count,
            "multi_seq_per_slice" => self.multi_ref = (number >= 0).then_some(on),
            "embed_ref" => {
                self.embed_ref = match number {
                    0 => Embed::No,
                    1 => Embed::Given,
                    2.. => Embed::Consensus,
                    _ => Embed::Auto,
                }
            }
            "no_ref" => self.no_ref = on,
            "lossy_names" => self.lossy_names = on,
            "store_md" => self.store_md = on,
            "store_nm" => self.store_nm = on,
            "filter" => self.filter = Some(value.to_string()),
            "level" => self.level = Some(parse_integer(value.as_bytes(), 0).0),
            "nthreads" => self.threads = Some(number),
            "fast" => self.set_profile(Profile::Fast, 10_000),
            "normal" => self.profile = Profile::Normal,
            "small" => self.set_profile(Profile::Small, 25_000),
            "archive" => self.set_profile(Profile::Archive, 100_000),
            "version" => {
                let known = [(1, 0), (2, 0), (2, 1), (3, 0), (3, 1)];
                let numbers = value.split_once('.');
                let numbers = numbers.map(|(major, minor)| (integer(major), integer(minor)));
                let found = known
                    .into_iter()
                    .find(|&(a, b)| numbers == Some((i64::from(a), i64::from(b))));
                self.version = found.ok_or(Refusal::BadValue)?;
            }
            _ if IGNORED.contains(&&key[..]) => {}
            _ => return Err(Refusal::UnknownKey),
        }
        Ok(())
    }

    fn set_profile(&mut self, profile: Profile, seqs_per_slice: usize) {
        self.profile = profile;
        self.seqs_per_slice = seqs_per_slice;
    }

    pub fn bases_per_slice(&self) -> usize {
        self.bases_per_slice.unwrap_or(self.seqs_per_slice * 500)
    }

    /// Level of BGZF compression, if an option changes it.
    pub fn bgzf_level(&self) -> Result<Option<u32>, Refusal> {
        Ok(match (self.level, self.profile) {
            (Some(-1), _) => Some(6),
            (Some(level @ 0..=9), _) => Some(level as u32),
            (Some(_), _) => return Err(Refusal::BadValue),
            (None, Profile::Normal) => None,
            (None, Profile::Fast) => Some(2),
            (None, Profile::Small | Profile::Archive) => Some(9),
        })
    }

    /// Whether the threads that were asked for are none, which BGZF refuses.
    pub fn lacks_threads(&self) -> bool {
        self.threads.is_some_and(|threads| threads < 1)
    }
}
