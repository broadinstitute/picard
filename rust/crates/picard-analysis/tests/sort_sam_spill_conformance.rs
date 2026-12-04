//! Conformance for `SortSam` spilling to `TMP_DIR` against Picard 3.5.0.
//!
//! The corpus carries an unsorted SAM of 600 records, most of them equal under the comparators,
//! and what Picard wrote sorting it with `MAX_RECORDS_IN_RAM=50`: twelve runs merged. The dump
//! only emits once the same sorts in memory wrote the same bytes. The port's binary sorts the same
//! input with the same threshold, so it spills as often, and must write every file byte for byte.

use std::io::Read;
use std::process::Command;

fn corpus() -> String {
    let p =
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/sort_sam_spill.txt.gz");
    let f = std::fs::File::open(&p).expect("corpus");
    let mut s = String::new();
    flate2::read::GzDecoder::new(f)
        .read_to_string(&mut s)
        .expect("corpus is gzip");
    s
}

fn unescape(s: &str) -> String {
    s.replace("\\n", "\n")
        .replace("\\t", "\t")
        .replace("\\\\", "\\")
}

fn from_hex(hex: &str) -> Vec<u8> {
    (0..hex.len())
        .step_by(2)
        .map(|i| u8::from_str_radix(&hex[i..i + 2], 16).unwrap())
        .collect()
}

fn payload(kind: &str, case: &str) -> String {
    corpus()
        .lines()
        .filter(|l| !l.starts_with('#'))
        .find_map(|l| {
            let mut it = l.splitn(3, '\t');
            (it.next()? == kind && it.next()? == case).then(|| it.next().unwrap_or("").to_string())
        })
        .unwrap_or_else(|| panic!("no {kind} {case} row"))
}

/// Runs the port's `SortSam` on the corpus input and returns the output and, if it wrote one,
/// the index.
fn sort(order: &str, ext: &str) -> (Vec<u8>, Option<Vec<u8>>) {
    let dir = std::env::temp_dir().join(format!(
        "sort-sam-spill-{}-{order}-{ext}",
        std::process::id()
    ));
    let tmp = dir.join("tmp");
    std::fs::create_dir_all(&tmp).unwrap();
    let input = dir.join("in.sam");
    std::fs::write(&input, unescape(&payload("sam", "input"))).unwrap();
    let output = dir.join(format!("out.{ext}"));
    let status = Command::new(env!("CARGO_BIN_EXE_SortSam"))
        .arg(format!("INPUT={}", input.display()))
        .arg(format!("OUTPUT={}", output.display()))
        .arg(format!("SORT_ORDER={order}"))
        .arg("MAX_RECORDS_IN_RAM=50")
        .arg(format!("TMP_DIR={}", tmp.display()))
        .arg(format!("CREATE_INDEX={}", order == "coordinate"))
        .status()
        .unwrap();
    assert!(status.success());
    assert_eq!(
        std::fs::read_dir(&tmp).unwrap().count(),
        0,
        "a run was left in TMP_DIR"
    );
    let out = std::fs::read(&output).unwrap();
    let index = std::fs::read(dir.join("out.bai")).ok();
    std::fs::remove_dir_all(&dir).unwrap();
    (out, index)
}

/// Where each BGZF block of `bam` starts, compressed and inflated.
fn block_starts(bam: &[u8]) -> std::collections::HashMap<u64, u64> {
    let (mut at, mut inflated, mut starts) = (0usize, 0u64, std::collections::HashMap::new());
    while at + 18 <= bam.len() {
        starts.insert(at as u64, inflated);
        let size = u16::from_le_bytes([bam[at + 16], bam[at + 17]]) as usize + 1;
        inflated += u64::from(u32::from_le_bytes(
            bam[at + size - 4..at + size].try_into().unwrap(),
        ));
        at += size;
    }
    starts.insert(at as u64, inflated);
    starts
}

/// The BAI with every virtual offset made an offset into the inflated BAM: the index of the same
/// records, whatever the deflater made of the blocks. The compressed bytes are not ported.
fn inflated_index(bai: &[u8], bam: &[u8]) -> Vec<u8> {
    let starts = block_starts(bam);
    let mut out = bai.to_vec();
    let mut at = 4;
    let int = |at: &mut usize| {
        let v = i32::from_le_bytes(bai[*at..*at + 4].try_into().unwrap());
        *at += 4;
        v
    };
    let rewrite = |out: &mut Vec<u8>, at: usize| {
        let v = u64::from_le_bytes(out[at..at + 8].try_into().unwrap());
        let inflated = starts[&(v >> 16)] + (v & 0xFFFF);
        out[at..at + 8].copy_from_slice(&inflated.to_le_bytes());
    };
    for _ in 0..int(&mut at) {
        for _ in 0..int(&mut at) {
            let bin = int(&mut at);
            let chunks = int(&mut at);
            for chunk in 0..chunks {
                // The metadata bin's second "chunk" is two counts, not offsets.
                if !(bin == 37450 && chunk == 1) {
                    rewrite(&mut out, at);
                    rewrite(&mut out, at + 8);
                }
                at += 16;
            }
        }
        for _ in 0..int(&mut at) {
            rewrite(&mut out, at);
            at += 8;
        }
    }
    out
}

#[test]
fn the_spilled_coordinate_sort_and_its_index_are_byte_identical() {
    let (bam, bai) = sort("coordinate", "bam");
    let picard = from_hex(&payload("bam", "coordinate-bam"));
    assert!(
        htsjdk_bgzf::decompress_all(&bam).unwrap() == htsjdk_bgzf::decompress_all(&picard).unwrap(),
        "BAM differs"
    );
    assert!(
        inflated_index(&bai.unwrap(), &bam)
            == inflated_index(&from_hex(&payload("bai", "coordinate-bam")), &picard),
        "BAI differs"
    );
}

#[test]
fn the_spilled_queryname_sort_is_byte_identical_as_bam() {
    let (bam, _) = sort("queryname", "bam");
    assert!(
        htsjdk_bgzf::decompress_all(&bam).unwrap()
            == htsjdk_bgzf::decompress_all(&from_hex(&payload("bam", "queryname-bam"))).unwrap(),
        "BAM differs"
    );
}

#[test]
fn the_spilled_queryname_sort_is_byte_identical_as_sam() {
    let (sam, _) = sort("queryname", "sam");
    assert_eq!(
        String::from_utf8(sam).unwrap(),
        unescape(&payload("sam", "queryname-sam"))
    );
}
