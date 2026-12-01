# Eight-point Walsh–Hadamard transform in 21 adders at depth five

[This 21-instruction circuit](h8-21-depth5.txt) computes the exact, unscaled eight-point Walsh–Hadamard transform. It gives an intermediate arithmetic size–depth choice alongside published circuits with 19 adders at depth six and 22 adders at depth four. **For the FPGA and interface tested here, the published Alman–Rao circuit used fewer cells and achieved a higher median estimated clock than the 21-adder candidate.** No global arithmetic record or physical-board result is claimed.

For inputs \(x_0,\ldots,x_7\), output \(y_j\) is \(\sum_i(-1)^{\operatorname{popcount}(i\,\&\,j)}x_i\). Each two-input addition or subtraction costs one gate. Fanout, signs and power-of-two shifts are free. The candidate uses only coefficients ±1 and ±2, with no output rescaling. Depth counts dependent binary adders on the longest path. The textbook butterfly uses 24 adders at depth three. [Sussman’s circuit models and comparison](https://github.com/jacobalansussman/wht-fewer-operations/tree/bbb7f830d8c5612465a9922ace566750ce6d09d2).

## Exact verification

~~~sh
python verify.py
~~~

The checker needs only Python 3.10 or newer. It propagates exact coefficient vectors, checks all 64 matrix entries and recomputes the count and depth. It also tests the arithmetic, input sign extension and output wiring of the four measured Verilog files. Both the original Alman–Rao program and a version with its internal shifts moved to downstream adders are checked exactly.

## FPGA comparison

We synthesized signed 8-bit inputs and signed 11-bit outputs using Yosys 0.23 (`7ce5011c24b`) and placed and routed the results with nextpnr-ice40 0.4-1+b1 for an iCE40HX8K, CT256 package. The interface registers every input and output in one clock domain. All additions are combinational between those two banks. The timing constraint was 50 MHz, with no pin-placement constraints. The integer Verilog works modulo \(2^{11}\); every mathematical output fits the signed range. To avoid truncation before the internal halving in the original Alman–Rao codelet, its input doublings and common factor before that halving were moved through the linear circuit. The Verilog contains no right shifts.

| Circuit | Adders | Depth | Logic cells | Post-route frequency estimates, seeds 1–5 (MHz) | Median (MHz) |
|---|---:|---:|---:|---|---:|
| Sussman 19 | 19 | 6 | 375 | 68.09, 66.78, 64.20, 70.68, 72.04 | 68.09 |
| Candidate | 21 | 5 | 376 | 73.10, 75.06, 72.55, 74.05, 75.38 | 74.05 |
| Sussman 22 | 22 | 4 | 385 | 89.33, 90.93, 90.35, 92.34, 91.80 | 90.93 |
| Alman–Rao 22 | 22 | 6 | 307 | 77.13, 72.96, 77.26, 75.74, 77.76 | 77.13 |

The Alman–Rao design used the fewest cells. Sussman’s shallow 22-adder design had the best estimated clock on all five seeds. Logic depth alone overlooks word widths, carry chains, and routing. These are tool estimates specific to the RTL and target. No energy or board measurements were made. [Captured tool results](hardware/place-route.txt) · [Alman and Rao, Algorithm 5](https://arxiv.org/abs/2211.06459).

With those tools installed, reproduce all 20 routes from this directory:

~~~sh
sh hardware/place-route.sh ./build-hx8k
~~~

## Bounded synthesis

We collected the intermediate linear forms from three published circuits and their transposes. We normalized each form up to sign and power-of-two scaling. In the resulting 79-form vocabulary, a SAT solver chose the gates and dependency schedule. An independent checker then verified the emitted circuit over the integers. Running the following writes a machine-readable witness in this directory:

~~~sh
uv run --with python-sat==1.9.dev25 python synthesize.py --trials 1 --images 0 --gates 21 --depth 5 --budget 500000
~~~

The source programs are pinned to `bbb7f830d8c5612465a9922ace566750ce6d09d2`: [19 adders](https://github.com/jacobalansussman/wht-fewer-operations/blob/bbb7f830d8c5612465a9922ace566750ce6d09d2/tools/circuits/programs/generated/G_unit8_19gates.txt), [20-adders family member](https://github.com/jacobalansussman/wht-fewer-operations/blob/bbb7f830d8c5612465a9922ace566750ce6d09d2/tools/circuits/programs/generated/G_family_8.txt) and [22 adders at depth four](https://github.com/jacobalansussman/wht-fewer-operations/blob/bbb7f830d8c5612465a9922ace566750ce6d09d2/measurements/2026-10-22/circuits/h8_G22_depth4.txt). The [Alman–Rao codelet](https://github.com/jacobalansussman/wht-fewer-operations/blob/bbb7f830d8c5612465a9922ace566750ce6d09d2/measurements/2026-10-22/circuits/h8_ar22.txt) is from the same archived comparison. Upstream files retain their source comments and [Apache 2.0 license](reference/LICENSE.upstream).

## Prior work checked

The upstream archive contains 21-adder circuits. A bounded replay inspected 433 distinct eight-labeled text files below 30,000 bytes, and the parser reconstructed complete Walsh outputs in 38. Three reconstructed witnesses used 21 adders, at depths seven, seven and six. None of the 38 used at most 21 adders at depth at most five. This check does not cover every file format, alternative factorizations of the same graphs, or results outside the archive. It establishes a distinct comparison point in the inspected set. [Per-file replay](reference/upstream-scan.json) · [Earlier upstream 21-adder circuit](https://github.com/jacobalansussman/wht-fewer-operations/blob/bbb7f830d8c5612465a9922ace566750ce6d09d2/tools/circuits/programs/as_found/h8_21gates.txt).

The archived comparison files are reproduced under the upstream Apache 2.0 license. [Original attribution notice](reference/NOTICE.upstream)
