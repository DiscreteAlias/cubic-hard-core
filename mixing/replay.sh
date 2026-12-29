#!/usr/bin/env bash
# Run from the directory containing this script and walks.cpp.
# OMP_NUM_THREADS controls the search and the read-only verification pass.
# CERT_DIR, if set, also retains the verified integer tables.
# GRAPH_DIR, if set, supplies already-generated text graphs.
set -euo pipefail
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}"
cxx="${CXX:-g++}"
src="$(cd -- "$(dirname -- "$0")" && pwd)"
work="$(mktemp -d "./mixing-replay.XXXXXXXX")"
trap 'rm -rf -- "$work"' EXIT
if [[ -n "${CERT_DIR:-}" ]]; then mkdir -p -- "$CERT_DIR"; fi

common=(-O3 -std=c++17 -fopenmp -march=native)
if [[ -z "${GRAPH_DIR:-}" ]]; then
    "$cxx" "${common[@]}" "$src/walks.cpp" -o "$work/walks"
fi
for variant in zero band; do
    flags=()
    if [[ "$variant" == zero ]]; then flags=(-DZERO); fi
    "$cxx" "${common[@]}" "${flags[@]}" -ffast-math "$src/search.cpp" -o "$work/search-$variant"
    "$cxx" "${common[@]}" "${flags[@]}" "$src/verify.cpp" -lgmpxx -lgmp -o "$work/verify-$variant"
done

run_band() {
    local name="$1" memory="$2" extra="$3" count="$4" variant="$5"
    local low="$6" high="$7" iterations="$8"
    local graph="$work/$name.txt"
    local save=()
    if [[ -n "${GRAPH_DIR:-}" ]]; then
        graph="$GRAPH_DIR/$name.txt"
    else
        "$work/walks" "$memory" "$extra" > "$graph"
    fi
    local digest
    digest=$(awk -v target="$name.txt" '$2 == target {print $1}' "$src/graphs.sha256")
    [[ -n "$digest" && "$(sha256sum < "$graph" | cut -d " " -f 1)" == "$digest" ]] || {
        echo "Unexpected graph contents for $name" >&2
        exit 1
    }
    local actual
    read -r actual < "$graph"
    if [[ "$actual" != "$count" ]]; then
        echo "Unexpected state count for $name ($actual, expected $count)" >&2
        exit 1
    fi
    if [[ -n "${CERT_DIR:-}" ]]; then save=("$CERT_DIR/$name.cert"); fi
    "$work/search-$variant" "$graph" "$low" "$high" "$iterations" - |
        "$work/verify-$variant" "$graph" "$low" "$high" - "${save[@]}"
}

run_band N8        8 0    8882 zero        0 94000000 24
run_band E2        8 1   29254 band 94000000 96350000 24
run_band N10      10 0  102625 band 96350000 97200000 26
run_band candidate 12 1 4749044 band 97200000 97770048 28
