# A comparison test for charge bounds in small switched circuits

**dIHlHIb** · [Paper](PAPER.md)

**A two-input dynamic NOR can repeat every 89 ps under a 45 nm transistor law, if its clock and data edges are ideal steps.** It evaluates for 50 ps and precharges for 39 ps. From 16 ps through the pre-switch limit at 50 ps the output is at least 935 mV when both inputs are low and at most 265 mV when either is high. This holds for every load from 12 to 16 fF, every fixed gate shift within ±30 mV and every disturbance within the budget below.

The bound comes from a theorem that also covers two earlier results, derived again here:

* a storage cell at 0.56 V keeps its bit under 0.122875 fC of disturbance per node in every sliding 10 ps ([original](https://github.com/dIHlHIb/sram-hold-charge-certificate));
* a comparator input difference of 227.9 mV gives a lead of more than 2 ps ([original](https://github.com/dIHlHIb/voltage-time-comparator-certificate)).

**One further result is conditional.** A 64-cell read column can be observed at 125 ps and precharged in 37 ps, instead of 150 and 50, *if* the current, charge and storage bounds of [this repository](https://github.com/dIHlHIb/sram-voltage-temperature-read-window) hold. They are established there by interval computation, not in Lean. That repository does not itself claim the shorter clock. Details are in section 5.4 of the paper.

**The theorem is general. The program is not.** It accepts transistors with the source at a supply rail and works for one or two nodes. It certified a domino stage and a latch it was not written for. It failed on a three-node gate and cannot express a pass transistor.

## What is proved, and how

| Part | How it is checked |
|---|---|
| Comparison theorem, abstract form | Lean 4.19 with Mathlib, standard axioms only |
| Bounds on transistor charge and current | Outward-rounded interval arithmetic in C++, not Lean |
| Coverage, resets, voltage claims | Exact integers in Python, not Lean |
| Link between circuit and theorem, exponential memories | On paper |

No Lean theorem mentions a circuit. The integer sums in `Tables.lean` do not identify the circuit tiles. Even one zero sum suffices for drift rows once their inequalities are supplied. `Boundary.lean` shows this.

A separate simulator with its own device equations ran 15,512 allowed NOR traces, most of them adversarial, and broke no bound. The worst outputs it found were 972 mV and 200 mV.

## Replay

```sh
sh replay.sh                # saved bounds, Python 3.9+, about half a minute
sh replay.sh your_card.pm   # recomputes every device bound first, a few minutes
sh check/attack.sh your_card.pm   # optional: the independent simulator
```

For the Lean part, put `lean` 4.19.0 on `PATH` and set `MATHLIB_ROOT` to a Mathlib tree built for it. Without them the script says that Lean was not checked. The second form needs a C++17 compiler and the PTM 45 nm high-performance bulk card, which is **not** included. A card with other values is refused. Only macOS on arm64 was tested.

To try a circuit, run the second form once. Then copy a file in `cases/` and call `python3 synth.py cases/yours.json results/yours`. Do not share `build/`, since its programs contain values from the card. All voltages are integer mV, loads fF, times ps, charges decimal strings in fC. Each device is `["n" or "p", drain, gate, shift]`. The last phase of every case must be `idle`, and the circuit must return to the charge region it was launched from.

## Assumptions for the NOR

* One precharge pMOS and two nMOS, each 1 µm by 45 nm, 1 V, 27 °C. No keeper, footer or driven gate.
* Clock and data change together in one instant and then hold. Low is 0 to 10 mV, high 990 to 1000 mV. Data are low in precharge.
* Injected current carries at most 0.05 fC of absolute charge in every sliding 10 ps, across phases. Each transition may add up to ±0.03 fC.
* First launch between 960 and 1040 mV. Load and gate shifts stay fixed.
* The circuit equations have a continuing solution. Existence is not proved.

## AI use and review

AI systems were used heavily for the theorem, programs, text and checks. A separate AI reader reviewed the work, wrote the independent simulator and corrected the claims. **No human expert or journal has reviewed it.** No priority is claimed.

## Limits

* The device law is a mathematical model with stated choices (paper, section 8). There is no claim for silicon or agreement with SPICE.
* Finite clock edges, skew, supply noise, wires and loaded sensing are not covered.
* The interval code, compiler and floating-point environment are trusted.
* The timings are sufficient, not best possible. A rejected circuit is not shown to fail.

Code and data are under the [MIT license](LICENSE). `sources/` holds excerpts of the three repositories above with their own licenses.
