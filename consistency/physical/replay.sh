#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d "$PWD/build.XXXXXXXX")
trap 'rm -rf -- "$tmp"' EXIT
export TMPDIR="$tmp"
sha256sum --quiet -c SHA256SUMS
(cd ../../radii && sha256sum --quiet -c <<'HASHES'
429af7cdbf0ef9a2611431a62a109dad033d3cdfbd21d8e8a63e7ed771b6d191  six/transfer.hpp
97555d52e1d9c1321686435c7f00c597af0d84acd4a73b95116eb579864b984b  crosscheck.cpp
HASHES
)
# The opposite-parity transfer needs only a set of holes and its site filter.
sed -e '/^int main(/,$d' \
    -e 's/bool root_occupied)/bool root_occupied,const std::set<Site>\& absent)/' \
    -e 's/if (dist(p)<=radius/if (!absent.count(p) \&\& dist(p)<=radius/' \
    ../../radii/crosscheck.cpp >"$tmp/other.hpp"
g++ -O3 -std=c++17 -I../../radii/six -I"$tmp" geodesic.cpp -lgmpxx -lgmp -o "$tmp/check"
"$tmp/check" | tee "$tmp/geodesic.log"
cmp geodesic.log "$tmp/geodesic.log"
