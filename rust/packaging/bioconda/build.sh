#!/bin/bash
set -euxo pipefail
cargo-bundle-licenses --format yaml --output THIRDPARTY.yml
# The `dist` profile is the one the release ships.
cargo build --profile dist --locked
for src in crates/picard-analysis/src/bin/*.rs; do
  install -Dm755 "target/dist/$(basename "$src" .rs)" "${PREFIX}/bin/$(basename "$src" .rs)"
done
install -Dm755 packaging/picard "${PREFIX}/bin/picard"
