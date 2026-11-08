#!/bin/sh
set -eu

root=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
tmp_dir=$(mktemp -d)
trap 'rm -rf "$tmp_dir"' EXIT HUP INT TERM
cd "$root/calc_en"

check_reference() {
    script=$1
    expected=$2
    actual="$tmp_dir/$expected"

    printf 'Checking %s ... ' "$script"
    python3 "$script" > "$actual"
    diff -u "reference_output/$expected" "$actual"
    printf 'PASS\n'
}

check_reference bbo.py out_tableS1.txt
check_reference splitter.py out_splitter.txt
check_reference filters.py out_filters.txt
check_reference pert.py out_pert.txt
check_reference budget.py out_budget.txt
