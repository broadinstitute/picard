
## Install

Each archive holds the 121 tool binaries (`bin/SortSam`, `bin/MarkDuplicates`, ...), a `bin/picard`
dispatcher for scripts written `picard <Tool> ...`, and the licences. The Linux binaries need glibc
2.17 or later; the macOS ones need Apple silicon.

```sh
v=@TAG@
t=x86_64-unknown-linux-gnu   # or aarch64-unknown-linux-gnu, aarch64-apple-darwin
curl -fLO https://github.com/IPNP-BIPN/picard-rs/releases/download/$v/picard-rs-$v-$t.tar.gz
curl -fLO https://github.com/IPNP-BIPN/picard-rs/releases/download/$v/picard-rs-$v-$t.tar.gz.sha256
shasum -a 256 -c picard-rs-$v-$t.tar.gz.sha256
tar xzf picard-rs-$v-$t.tar.gz
export PATH=$PWD/picard-rs-$v-$t/bin:$PATH
SortSam --version
picard MarkDuplicates --INPUT in.bam --OUTPUT md.bam --METRICS_FILE md.txt
```

`SHA256SUMS` lists every archive's checksum.
