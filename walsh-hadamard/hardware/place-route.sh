#!/bin/sh
set -eu
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
[ "$#" -eq 1 ] || { echo "Pass an output directory for generated JSON, ASC and logs"; exit 1; }
out=$1
mkdir -p "$out"
for circuit in baseline19 alternative21 baseline22 almanrao22
do
  yosys -Q -q -p "read_verilog \"$here/$circuit.v\"; synth_ice40 -top top -json \"$out/$circuit.json\""
  for seed in 1 2 3 4 5
  do
    log="$out/$circuit-$seed.log"
    nextpnr-ice40 --hx8k --package ct256 --json "$out/$circuit.json" \
      --asc "$out/$circuit-$seed.asc" --seed "$seed" --freq 50 \
      --pcf-allow-unconstrained > "$log" 2>&1
    printf '%s seed %s\n' "$circuit" "$seed"
    grep 'ICESTORM_LC:' "$log"
    grep 'Max frequency' "$log" | tail -1
  done
done
