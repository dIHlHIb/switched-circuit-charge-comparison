# A comparison test for charge bounds in small switched circuits

**dIHlHIb**

*Written and checked with heavy use of AI systems. An AI reader separate from the author reviewed it and rewrote parts. No human expert or journal has reviewed it.*

## 1. Results and status

All statements concern a mathematical transistor law, not silicon. "Interval" means outward-rounded computation by the programs here, trusted and not verified in Lean.

| Result | Value | Status |
|---|---|---|
| Comparison theorem for moving charge bounds, disturbance budgets, resets | sections 2 and 3 | Paper proof. Lean proof of the abstract form |
| Two-input dynamic NOR, 1 V, 27 °C, **ideal instantaneous clock and data edges** | repeats every **89 ps** (50 evaluate, 39 precharge), read from 16 to 50 ps, high ≥ 935 mV, low ≤ 265 mV | Interval bounds plus the theorem |
| Storage cell in hold at 0.56 V, known result derived again | 0.122875 fC per node in every sliding 10 ps | Interval bounds plus the theorem |
| Comparator race, known result derived again | 227.9 mV input difference gives a lead above 2 ps | Interval bounds plus a limiting form of the theorem (section 5.3) |
| 64-cell read column, shorter clock | observe at 125 ps and precharge 37 ps (published: 150 and 50) | **Conditional** on bounds from another repository. See section 5.4 |

The netlist program handles only transistors whose source sits at a supply rail. It is not a general circuit verifier. Section 6 says what happened on circuits it was not written for.


## 2. Theorem

Use physical time in ps, signed total terminal charge in fC and current into a node in mA. Keep parameters in a closed box and any specified correlations. A trajectory is any continuing solution satisfying charge balance almost everywhere with locally absolutely continuous total charges between switches. The current may be a selection from a set-valued law. Auxiliary coordinates used for barriers must have the stated continuity and balances. No differentiability of an input voltage is implicit. This theorem is about *every such solution*. It does not produce solutions.

Divide a run into locally finite phases, possibly ending at events. Subdivide at any certificate knots. On each piece use a continuous increasing progress variable $\tau\in[0,T]$ starting at zero. Physical time is the default. An event clock needs an independently checked progress bound, for instance $0<m\le d\tau/dt\le M$. In that case divide physical rates by the actual speed before enclosing. A deadline follows from the lower speed bound. A piece may be truncated at any time before its planned end.

Maintain finitely many inequalities

$$w_i=P_i-K_i-A_i\le0.$$

Normally $P_i=p_i^\top z$ for total charge $z$, with fixed signs and reference within a piece, and $K_i$ affine in progress. More generally allow an absolutely continuous function of charge, controls and history with a verified balance, including inverse-charge coordinates, auxiliary clocks and clipped potentials. A changing reference must be differentiated or paid for in the jump. $A_i\ge0$ is a disturbance allowance carried by the trace. Include continuous domain guards as extra gaps if needed. Extend gaps continuously at endpoints. Different pieces can have different faces by padding unused ones with $-1$.

Use these tests, including endpoints where indicated.

1. **Entry.** All gaps are nonpositive throughout the allowed start set.
2. **Balance.** For every interval $[s,t]$ of a piece on which $w_i\ge0$,
   $w_i(t)-w_i(s)\le\int_s^t v_i(\tau)\,d\tau$ with integrable $v_i$. This follows for instance from an a.e. upper bound on the derivative of an absolutely continuous gap. The condition is vacuous on a guard shown strictly negative throughout the collar.
3. **Finite table.** Choose a rational $\epsilon>0$ in gap units (rescale individual gaps as needed). At almost every point with all $w_j\le\epsilon$, each face has a covering record. The record supplies
   $P_i-K_i\le H$, $v_i\le D+\lambda A_i$ when $w_i\ge0$, and $w_j-cw_i\ge L$. Unused link fields can take $j=i,c=1,L=0$. At least one comparison must pass

   $$H<0\qquad\text{or}\qquad \lambda\ge0,\ D+\lambda H\le0
          \qquad\text{or}\qquad c\ge0,\ L>\epsilon.$$

   Thus the flow test is weak, even at entry equality. The **positive collar** matters. A test only at exact equality with a weak sign is unsafe for nonunique flows, as $x'=\sqrt{\max(x,0)}$ starting from zero shows.
4. **Readout.** At all requested times, including event endpoints and the specified sides of switches, every covered record consistent with $w\le0$ implies the claim. This is a set inclusion using the same tables, with pointwise coverage even at exceptional times. For an observation interval, check all pieces it touches. Time bounds or guards used to establish coverage must themselves be proved.
5. **Transfer.** For every enabled transition, the reset relation maps the old conclusion into the new entry inequalities, including the history and the change of charge law. One finite witness is $w^+_i\le b_i+\sum_j M_{ij}w^-_j$ with $M_{ij}\ge0,b_i\le0$. A box inclusion from retained records works too. For unchanged directions and memory and charge jump $J$, it suffices that $K_i^+\ge K_i^-+\sup p_i^\top J$. A control jump can change voltage even with $J=0$. Check landing in the new chart separately.

Then every gap stays nonpositive throughout the run and every readout holds. This includes infinite runs by finite prefixes. A final infinite piece uses arbitrary finite truncations. An enabled stopping event requires only the prefix up to it. A proof that an event occurs needs either a clock or an additional progress argument.

## 3. Proof

In the collar, suppose $w_i\ge0$. The first alternative fails since $A_i\ge0$. The last would give $w_j>\epsilon$. In the middle alternative $A_i\le H$ gives $v_i\le0$. This holds a.e., including any ties among faces.

If some gap is positive at $t$, put $d=\min(\epsilon,w_i(t))>0$. On $[0,t]$ take the first instant $u$ any gap reaches $d$. It exists by continuity and finiteness. Every gap is at most $d$ through $u$. For a face reaching $d$ take its last zero $s$ before $u$, which exists by entry and continuity. Its gap is nonnegative on $[s,u]$. Integrating gives $d\le0$, a contradiction. Readout and induction over switches finish the proof. This proof needs no cooperative sign pattern, no strict derivative and no choice of a single contact tile.

**Charts.** One may apply the proof up to the first chart boundary instead of including voltage guards among the faces. If every retained tile is strictly interior, reaching that boundary contradicts the result on the closed prefix. For continuous controls and a continuous voltage branch this uses only the intermediate value theorem. At jumps require the specified branch or an explicit landing check. A sufficient inverse test on a rectangular chart is strictly positive diagonal minus sum of absolute off-diagonals in every charge Jacobian row, uniformly over each segment, including one-sided slopes. For two voltages take their largest coordinate difference and integrate that row along the segment. Its signed charge difference is at least the minimum slack times the voltage distance in max norm. This gives injectivity and a Lipschitz inverse on the image. If the post-switch target charge lies strictly between the own-charge ranges on the two opposite voltage faces in each coordinate, Poincaré–Miranda gives existence there (ordinary intermediate values in one dimension). This does not establish global existence of the dynamical inclusion.

## 4. From device boxes to the test

Use closed parameter and state boxes covering the domain, intersected with branch conditions. Enclose projections from the sum of *all* attached terminal charges, load and mutual capacitors, and joint flows. Use the supremum of a projection over the whole box. Two corners need not suffice in an unordered system. With a known order one can instead place adverse coordinates at proved extremal corners on the appropriate face. The logic is identical. If $A_i\le C_i$, discard a tile as soon as a lower projection exceeds $\max K_i+C_i+\epsilon$. In a retained tile take $H=\sup P_i-\min K_i$. For a link with $A_j-cA_i\le C_{ji}$ take

$$L=\inf(P_j-K_j)-c\sup(P_i-K_i)-C_{ji}.$$

For a piece of physical length $\Delta$, the ordinary affine levels have velocity $(b_i-a_i)/\Delta$. With linear signed projections, bound the undisturbed projected current above by $F_i$ on the tile. Use the following two constructions.

* Let $U_i(t)=\sum_k |p_{ik}|\int_0^t |u_k|$ with window bound $B_i$ every $W$ ps. If there are several window sizes, build the memories per input and sum. Extend injection by zero to the past. For $r_i\ge B_i/W$, define $A_i(t)=\max_{0\le s\le t}(U_i(t)-U_i(s)-r_i(t-s))$. Cutting a suffix into full windows and one remainder proves $0\le A_i\le B_i$. For $s\le t$ the increment lies between $U_i(t)-U_i(s)-r_i(t-s)$ and $U_i(t)-U_i(s)$, by keeping the old maximizing start or splitting according to whether the new one precedes $s$. Thus $A_i$ is locally absolutely continuous and cancels arbitrary pulse heights. Take $\lambda=0,D=F_i+r_i-K_i'$. Reusing the memory on both sides of a reset is essential.
* For $\lambda_i>0$ use $A_i(t)=\int_0^t e^{-\lambda_i(t-s)}dU_i(s)$. Differentiating the integrating factor gives $A_i'=U_i'-\lambda_i A_i$ a.e. Take $\lambda=\lambda_i,D=F_i-K_i'$. Peeling windows backwards gives $C_i=B_i/(1-e^{-\lambda_i W})$. The next section gives the link bound. Under a time change the entire derivative bound, including the decay and the level velocity in consistent units, must be transformed.

The budget is on external injected current. Extra switch charge in these tests is separately bounded. When a specification charges an impulse to the sliding budget, either account for its memory update or conservatively pay the impulse separately and keep the continuous-input budget.

### 4.1 Sharp common-history bound

This refinement replaces the independent maxima in the original hold test. For one input of budget $B$, a comparison of two exponential memories reduces to the integral against nonnegative charge of

$$h(t)=x e^{-bt}-y e^{-at},\quad t\ge0,\quad a,b>0,\quad x,y\ge0.$$

Here $t$ is age. The optimal horizon-independent upper bound under **all** sliding windows of length $W$ is $B$ times

$$
\begin{cases}
\sum_{k\ge0} [h(kW)]_+ & a\le b,\\
\displaystyle\sup_{s\ge0}\left(\frac{x e^{-bs}}{1-e^{-bW}}-
                         \frac{y e^{-as}}{1-e^{-aW}}\right) & a>b .
\end{cases}
$$

For $a\le b$ the positive part is decreasing. Window-by-window maxima are simultaneous in the limit. For $a>b$ and $x>0$, the positive part is unimodal and is positive on a terminal ray. To see why alignment is allowed, restrict first to any finite horizon and normalize $B=1$. For cumulative mass $F$ in age order, write the nonnegative integral using generalized quantiles $t(v)=\inf\{s:F(s)\ge v\}$. Except at the countably many flat levels of $F$, successive $t(v),t(v+1)$ are at least $W$ apart. Indeed a smaller distance would allow the window to extend a little past the pair and contain more than unit mass, by continuity and increase just to the right of the latter quantile. End levels have measure zero. The quantile substitution follows by checking indicators of initial intervals and taking positive simple approximations. Split $v=k+\theta$ and integrate over $0<\theta<1$. Each fiber is now a finite separated list.

Delete nonpositive terms. Move points towards a mode $m$ until spacing is exactly $W$. More explicitly, for adjacent points $l\le m\le r$ choose the replacement left point in $[l,r-W]\cap[m-W,m]$ and place the right point one period later. This intersection is nonempty. Extend the lattice to the left and right for the remaining points. Each left point moves right without passing the mode and each right point moves left without passing it. With points on only one side, move the nearest to the mode and extend in that direction. All resulting ages remain nonnegative. Starting at the first point, all future terms are nonnegative, so extending to infinity only increases the sum. Sum the two geometric series and integrate the fiber bound. Zero coefficients follow directly. Conversely arbitrarily many equal narrow pulses starting at the maximizing shift, spaced exactly $W$ apart, are feasible by periodic extension and approach the sum. This proves sharpness as a supremum over horizons. Different links need not attain their bounds together. Sum independent bounds across inputs.

For integer milli-rates, put $r=e^{-s/1000}$. The maximum of $Xr^b-Yr^a$ on $[0,1]$ (now using integer exponents) is at an endpoint or $r^{a-b}=bX/(aY)$. The program bounds coefficients by rational Taylor sums with a geometric remainder and brackets this root on a dyadic grid. For the decreasing case any uncomputed tail is bounded by the full positive exponential. No transcendental library is needed for these link tests.

### 4.2 Synthesis and what a failure means

On an integer mesh, fix the start levels $a$ and duration $\Delta$. Each retained tile forces the next level to satisfy $b_i\ge a_i+\Delta(F_i+r_i)$ unless the charge upper bound $q_i$ is below **both** endpoints. Therefore when $q_i<a_i$ the forced lower bound is the lesser of $q_i+1$ and that drift endpoint, in grid units. Retention can only grow when endpoints increase. Iterate componentwise maxima from lower bounds. For the stationary case the analogous drift threshold is $q_i+\lceil F_i/\lambda_i\rceil$. A link $n w_j-m w_i$ forces the alternative lower bound
$q_i+\lfloor(n(K_j+\epsilon-\inf P_j)+C)/m\rfloor+1$ where $C$ bounds $nA_j-mA_i$. Take the minimum over alternatives. These maps are monotone even for noncooperative flows. By induction any feasible vector above the seed majorizes all iterates. A stable vector is least within those fixed tests and search floor. An edge that is already retained cannot be removed by raising levels. A timeout, a failed jump, or a failed synthesis heuristic is not a circuit counterexample. Search need not be trusted when the final inequalities are replayed.

## 5. Applications

Units are V, fF, fC, mA and ps.

### 5.1 Switched netlist and the NOR

For each dynamic node let $z_i=C_i(v_i-0.5)+\sum_j C_{ij}(v_i-v_j)+\sum Q_{\mathrm{terminal}}$. The 0.5 V term is a *constant* reference with the actual fixed load. Replacing a moving capacitance by that constant would be invalid. Normalize a p device relative to its source at the high rail and apply a physical offset before normalization. Add gate charge and gate current if the gate is dynamic. Terminal currents reported by the law flow out of the node, so negate them. At a tied drain and gate add both terms, also in the Jacobian.

Use signed projections $+z_i,-z_i$. The two allowances can use the same reflected history for the node. The implementation rounds *up* to an integer rate covering the window. Each duration $\Delta$ uses a local time in $[0,1]$. With units $10^{-9}$, a step from $a$ to $b$ takes $H=q_{\max}-\min(a,b)$, $\lambda=0$ and $D=a+\Delta(F_{\max}+r)-b$. The collar is one unit. At switches, the same total charge coordinate changes by at most the specified jump, even though the terminal terms can change substantially. The two own-charge tests on opposite voltage boundary layers prove landing for all charges consistent with the post-jump constraints. **Edges are ideal.** All gates of a phase change in one instant and then hold their levels, and landing is instantaneous. Nothing is claimed for a finite edge, for skew between the clock and the data, or for contention while a real driver slews.

In each load cell, all cases start at the same vector of charge upper bounds calculated over the allowed voltage box in idle mode. Each ends back in that compensated charge set. On a new cycle the set of possible voltage launches can be larger than the first voltage box. The proof uses the charge set throughout. For every cycle the two active drives are selected independently of previous data. The gate offsets may be fixed over the run. The actual capacitor values and the reference used at a transfer must stay fixed. The observation claims follow directly from both endpoints of every retained voltage tile. In particular the assertion is checked on the whole step touching the first observation instant from the left.

**The NOR in numbers.** A precharge pMOS and two nMOS, all 1 µm by 45 nm, share the output. Sources and bodies are at ideal rails. The external load is fixed anywhere in 12 to 16 fF. Each gate has its own fixed shift within ±30 mV. A low drive is 0 to 10 mV and a high drive 990 to 1000 mV. The first launch is anywhere in 960 to 1040 mV. The disturbance current carries at most 0.05 fC of absolute charge in every sliding 10 ps, across phases. Each transition can in addition move the charge by up to ±0.03 fC. Data must be low during precharge, since there is no footer, and there is no keeper.

| Data | Output from 16 to 50 ps, certified (mV) | Worst found by simulation (mV) |
|---|---:|---:|
| 00 | 935 to 1150 | 972 to 1099 |
| 01, 10 | −50 to 265 | −4 to 200 |
| 11 | −50 to 60 | −4 to 11 |

The original schedule reads from 30 to 50 ps with 100 ps of precharge and certifies at most 55 mV for a single high input.

The simulation column comes from a separate program, `check/nor.cpp`, with its own transcription of the device equations. No violation occurred in 15,512 legal traces of the two schedules, 3,600 random and 11,912 from an adversarial search over loads, shifts, levels, jumps and pulse times. Simulation can only refute a bound, not prove it. Raising the disturbance to four times the budget did break the bounds, so the test can see a violation.

### 5.2 Hold cell

In the [public grid](https://github.com/dIHlHIb/sram-hold-charge-certificate/blob/main/src/enclose.hpp) the two coordinates measure errors $V-H,L$ and the high-node charge and current are negated. The reference at stored rails and zero bit lines uses the same six actual offsets, so the reference is fixed even for moving lines. The fixed supply, width, length, area, perimeter, shunts and offset box are the ones in the [source proof](https://github.com/dIHlHIb/sram-hold-charge-certificate/blob/main/PROOF.md). The exported initial charge enclosure is a hypothesis about the independently checked 0.25 mV start. It is not inferred from just the vertex of the first grid cell.

Each new projection is a signed integer pair of absolute sum four. $K$ and all charge and current endpoints use units of $2^{-42}$, outward at input. The decay constant is an integer $r$ divided by 1,000 per ps, freshly specified rather than obtained by rounding a claimed device bound. Put $h=\max pz-K$. The three choices in the theorem are exactly

- $h<0$,
- $1000\max pF+rh\le0$,
- $n(\min qz-K_q-1)-mh-C\ge1$ where $C$ bounds $nA_q-mA_p$.

For the third choice divide by $n>0$. The collar is one. The kernel coefficients per input are $x=n|q_i|$ and $y=m|p_i|$. Each bit-line jump may be connected by a continuous control path at fixed charge and history in the grid. The positive inverse slack gives locally continuous continuation on the chart. The edge tests prevent that continuation from escaping. This argument assumes the physical branch is the one reached by that continuation. Do not infer uniqueness outside the chart.

### 5.3 Coupled falling edges

Let drops $x,y$ be measured from 1 V. Following the [published normalization](https://github.com/dIHlHIb/voltage-time-comparator-certificate/blob/main/METHOD.md), put $a,b$ equal to the two diagonal capacitances including the coupling and $u,v$ equal to the net outward drain currents. The 1 fF mutual term gives

$$a x'-y'=u,\qquad b y'-x'=v,\qquad
x'=(bu+v)/(ab-1),\qquad
dy/dx=(av+u)/(bu+v).$$

The device table must give $a,b>1$, $u,v>0$. It also checks a narrow reverse-mode extension at the rail. The drop is an inverse-charge coordinate. A positive lower speed permits a time change until $x=0.52$. For the next two ps use $y'=(av+u)/(ab-1)$. Either phase has one gap $y-K$ and zero allowance. Each upper increment is an integer ceiling of the upper rate times the progress width. The measured integer difference between the two sides is the negative scaled debit. The first pieces before the actual launch drop can be skipped, since $K$ starts at 0.01 and is increasing. The upper solution can be much lower than $K$ in later pieces. That is why a local velocity bound on the opposing drop suffices only when $y\ge K$. In the tail the independent enclosure of $x$ must cover every earlier admissible $y$.

For lower comparison use $K-y$. Increasing $y$ starts each segment at or above the previous lower bound until it trips. On an excursion with $y\le K$, the certified vertical band therefore suffices. Stop on hitting the threshold and permit overshoot of the final lower bound in the arithmetic. This is a bound on an existing trajectory for the adverse parameters, so the existence argument for that witness is an additional premise.

For the positive certificate, if $g_A$ is the shifted fast gate in microvolts, $683950\le g_A\le930000$ and $420000\le g_B\le\min(666050,g_A-167900)$. This follows from the mean, difference and offset ranges. On a closed band use its right endpoint in the last upper bound. The replay checks coverage in $g_A$ and the faster load at each band. The source front end covers the opposing gate up to that limit and its entire load range. The detector is an ideal observer. A crossing of the latest fast threshold dominates every actual fast crossing. Staying below the earliest slow drop through two more ps proves the lead for every allowed threshold.

**Where the collar comes from here.** The other two applications test every box within a fixed positive collar. The race program does not. On a segment $[x_0,x_1]$ it encloses the slope for all $y$ from the starting level up to a roof $R\ge b$, where $b$ is the final level, and $R=b$ is allowed. The theorem still applies. The level $K$ is strictly increasing, so on $[x_0,x_1-\delta]$ it stays below $b$ and $\epsilon=b-K(x_1-\delta)>0$ is a collar inside the enclosed band. Apply the theorem there and let $\delta\to0$ by continuity. For the lower comparison, the band contains every $y\le K$ that a monotone trajectory can still have.

### 5.4 Conditional shorter column schedule

**Status first.** This section contains no new device computation. It takes current, charge and storage bounds from the public repository [sram-voltage-temperature-read-window](https://github.com/dIHlHIb/sram-voltage-temperature-read-window) and shows that they allow a shorter clock.

* *Are those bounds proved there?* By interval computation, yes. The repository holds 170 saved records covering the supply and temperature range. Its own checker passes, and all 170 records meet every ceiling used below. We regenerated the ten records for 80 to 85 °C from the device card and they were identical. The other 160 were not regenerated here.
* *Are they proved in Lean?* No. The Lean files there and here take such bounds as hypotheses.
* *Does the repository claim the shorter clock?* No. Its paper states 150 and 50 ps. Its storage test holds at all times and its return to readiness uses 16 one-ps steps, so neither depends on those two numbers. The step to 125 and 37 ps is the calculation below, made on paper and in `column.py`.

The calculation accepts the [published coarse caps](https://github.com/dIHlHIb/sram-voltage-temperature-read-window/blob/main/verify.py) and the storage, ready and potential bounds from the [column proof](https://github.com/dIHlHIb/sram-voltage-temperature-read-window/blob/main/paper.tex). In particular it assumes those local bounds hold whenever the corresponding word-line and readiness hypotheses hold, independently of an absolute clock label. There is no extrapolation to a new voltage, temperature, clamp or waveform. Use 64 cells, 90–110 fF lines, fixed 0.95–1.05 V, 0–85 °C, fixed gate shifts up to 30 mV, 0.05 fC per storage node and 0.10 fC per line per sliding 10 ps. Keep the original launch, continuous voltage and ideal controller hypotheses. The selected word lines reach the top 20 mV by 10 ps and hold there through sampling. Fall takes at most 4 ps. Unselected rows stay off. Precharge has conductance at least 60 mS and starts at full deselection.

Keep the storage chart throughout. Each storage step uses the reflected construction with $r=.005$ and the support test above with the published normals. Inactive rows must satisfy the ready chart. At full deselection use the published change of reference and the 16 one-ps steps to return to readiness. The primary test remains in effect. This part does not use 150 or 50 ps. Storage guard and line comparisons hold jointly on a prefix cut at the first violation of either guard.

For lines, a threshold comparison of adverse charge against a moving affine bound starts on the last suffix on the adverse side of a chosen trigger. Only that suffix is needed. The memory on the suffix can be started at zero for this single comparison since every subinterval obeys the global window condition. Do not clear the underlying disturbance restriction. After subtracting compensating storage potentials, integrate the signed line balance. An adverse current ceiling less than the restoring rate by $r>0$ bounds the change by $B-rt$ over a suffix of length $t$ after paying residual spans, potential widths and head noise $B$ once. Equivalently use a level with velocity $-r$ in the theorem and apply readout at the end. A conservative reference slope interval is [138,170] fF. Use the published instantaneous keeper/sink and second branch saturating at $M=5$ or 10 mA. Write $k$ for selected count, $j=64-k$, and $w=0$ or $.1$ for the optional widening of **joint line bounds**. A fixed count requires all 12 comparisons in [column.py](column.py).

- The first four protect the evaluation guard using the full source over drops .15 to .29 V and the sink over rises .01 to .09 V. A favorable rate and an endpoint cost below the corresponding reference span forbid either exit.
- Two more forbid an all-high drop from .01 to .03 V. This uses the ready-low clipped potential from the source. It charges the maximum width separately from the compensated leakage ceiling. It is independent of the earliest sampling time.
- For a selected low put $B=.1+.00005j+.23k+1.10$ and $r=.34(1-w)-.0725-.0005(1+w)k$. The term .0725 pays .060 controller current, .010 line noise rate and .0025 storage compensation. Three tests are $r>0$, $B<.04(138)$ and $(t-10)r>B+.16(170)$. The first two exclude return from a .11 V drop to .07 V. The last handles a line that never reached .11, starting up to .09 V above the rail at 10 ps. The controller then supplies at most .060 mA. These comparisons persist for all later observation times until deselection.
- In precharge two more comparisons prevent .01 V outward movement beyond the evaluation guards. The worst minimum magnitude of restoration is $.09(60)=5.4$ mA before paying line noise rate. From 16 ps onward use the shifted signed line charge from the paper, subtracting half the ready residual span on either side of its midpoint. Its positive part is restored at least at rate $.35$ per ps because $.35(170)\le60$. Use the decaying bound with initial excess at most $51$ fC and the ready current ceiling $64(.0015)(1+w)$ mA. The final test at precharge length $p$ is

$$51e^{-.35(p-16)}+64(.00005+.0015(1+w)/.35)+.1/(1-e^{-3.5})<.003(138).$$

Here the ready residual span is repaid in full. Use the final positive segment if the excess crosses zero. The inequality persists for longer precharges. It restores the 3 mV line entry condition and all storage rows are ready, establishing transfer. All exponential upper bounds used here are reciprocals of degree-31 positive Taylor sums. The shorter clock follows only from these hypotheses. The comparison is silent about shorter times that fail these particular tests.

| Rows enabled | Evaluation cap per line | Line-current widening | First observation | Precharge |
|---:|---:|---:|---:|---:|
| up to 4 | 5 mA | 0 | 121 ps | 37 ps |
| up to 4 | 5 mA | 10% | 137 ps | 42 ps |
| up to 8 | 10 mA | 0 | 125 ps | 37 ps |
| up to 8 | 10 mA | 10% | 143 ps | 42 ps |

The restart margin is under 0.001 fC with these rounded ceilings, so these are not design recommendations.

## 6. How general is it?

The theorem is general. The program is not. We gave the unchanged program circuits its author had not tried.

| Circuit | Outcome |
|---|---|
| Dynamic gate driving a static inverter (domino stage, 2 nodes) | **Certified**, after enlarging the voltage chart to 1300 mV. 12 and 30 fF loads, 80 ps evaluate, 120 ps precharge, 20 mV grid, 15 s |
| Cross-coupled latch in hold (2 nodes) | **Certified at 20 fF per node**, 10 s. Rejected at 15 fF and below, where the landing test is too coarse |
| Two dynamic stages with an inverter between (3 nodes) | **Not certified** in two attempts on a 50 mV grid |
| Sample-and-hold with a pass transistor | **Cannot be written.** Sources must be at a rail |
| Clock feedthrough by a capacitor from a gate pin | **Cannot be written.** Capacitors join state nodes only. Feedthrough inside the transistor is included |

A user has to know the device conventions, choose a launch box that the circuit really returns to, choose the voltage chart and grid, and read a Python assertion when it fails. The landing test compares whole faces of the voltage chart and runs even when nothing switches. That is what rejects light loads. A rejection says nothing about the circuit. Cost grows with the power of the node count, and three nodes is the practical end. The hold cell and the comparator did not go through this program. Each has its own front end.

The domino and latch certificates also survived 100 and 60 simulated traces of `check/two.cpp`. That is a light test: 20 further traces of each at eight times the budget (`build/two` with 8 as its factor, not part of `check/attack.sh`) did not break them either.

## 7. What Lean checks

* `Barrier.lean` proves sections 2 and 3 in abstract form: from an integrated balance, almost-everywhere coverage by records, the three-way test with a collar, entry and resets, every gap stays nonpositive over all phases.
* `History.lean` proves that a sliding budget gives a bounded, continuous memory that cancels the disturbance. It is not joined to `Barrier.lean` for a concrete circuit. The exponential memory and section 4.1 are on paper only.
* `Tables.lean` re-adds integers exported by the programs, 8,549 lines of which 2,714 are distinct. **This adds no strength to the final theorem.** The theorem `applied` does not tie a trace row to the line belonging to its own circuit, phase or time. `Boundary.lean` proves that the single line 0 + 0 ≤ 0 would serve every row that passes by drift.
* No Lean theorem mentions the NOR, the cell, the comparator or the column. Their device bounds, coverage, voltage claims and resets are checked by the programs. No axioms beyond `propext`, `Classical.choice` and `Quot.sound` are used.

## 8. The device law

The law follows the BSIM4 4.8 equations with 45 nm PTM high-performance parameters at 27 °C, with these choices. The saturation and charge equations are quasi-static. Gate and body resistance are left out, though the public card switches them on. The charge model uses the second formulation of the C–V threshold (`cvchargemod` 1), though the card does not set that selector and its usual default is 0. The independent evaluator agrees with the certified interval bounds of all drain and gate currents and charges at 10,080 test points. A first version of it used another form of the gate charge and disagreed in charge. The agreement is for the documented charge-balanced form. With either alternative (selector 0, or the other gate charge) the simulated NOR also stayed inside every bound, in more than 11,000 traces, but the certificate is only for the law as chosen.

## 9. Limits

* Continuing solutions are assumed. Existence is not proved.
* The interval code, compiler, floating-point environment and equations are trusted.
* No claim for silicon, SPICE equivalence, finite clock edges, supply noise, wires, loaded sensing, other temperatures or other processes (except as section 5.4 states).
* Timings are sufficient, not necessary, and the certified output can overshoot to 1150 mV with no statement about oxide stress.
* For the cell, 1% more disturbance is not certified. For the comparator the range from 227.83 to 227.90 mV is open.


## 10. Prior work and what is new

The search covered the approaches listed here and does not establish priority.

| Line of work | What was already available | Consequence here |
|---|---|---|
| [Angeli and Sontag, Monotone Control Systems](https://stuff.mit.edu/afs/athena.mit.edu/user/e/s/esontag/www/FTPDIR/angeli-sontag-monotone-TAC03.pdf) and [Coogan, mixed monotonicity tutorial](https://coogan.ece.gatech.edu/papers/pdf/coogan2020mmtutorial.pdf) | Order-preserving trajectories with inputs and interval bounds through ordered embeddings. [Abate, Dutreix and Coogan](https://coogan.ece.gatech.edu/papers/abate2020tightdecomp.html) give tight decomposition functions. | A cooperative model can simplify a support calculation. In a noncooperative one the box has to enclose all relevant inputs. No new order theory. |
| [Prajna and Jadbabaie, HSCC 2004](https://web.mit.edu/~jadbabai/www/papers/hscc04_2.pdf) and [Prajna et al., worst-case and stochastic verification](https://web.mit.edu/~jadbabai/www/papers/TAC05-Barrier.pdf) | Safety by inequalities along flows plus discrete transitions. | Introducing time as a state, adjoining memory variables and moving sublevel sets are standard. The positive collar and last-zero proof are convenient sufficient conditions. |
| [Lohmiller and Slotine, Automatica 1998](https://www.mit.edu/~nsl/preprints/contraction.pdf) | Differential contraction and convergence of nearby trajectories. | Decay of a scalar excess on a restricted set needs less than incremental convergence. Charge-Jacobian dominance here certifies inversion. It says nothing about contraction of the dynamics. |
| [Le Boudec and Thiran, Network Calculus](https://leboudec.github.io/netcal/latex/netCalBook.pdf) | Arrival constraints and backlog as a supremum over suffixes. | The reflected-window construction is classical. The independent maximization in fixed windows for decaying histories is elementary. |
| [Greenstreet and Mitchell, polygonal projections](https://www.cs.ubc.ca/~mrg/mypapers/hs99.pdf), [Yan et al., arbiter](https://www.researchgate.net/publication/220884334_Verifying_an_Arbiter_Circuit), [Song, Yu and DinakarRao, SRAM](https://mason.gmu.edu/~spudukot/Files/TCAD14.pdf) | Continuous-state circuit reachability and verification of race-sensitive behavior and storage stability under parameter variation. | Transistor reachability and variation coverage have substantial precedents. A certificate for a template trades generality for cheaper replay. |
| [Peng et al., theorem proving and SMT for analog circuits](https://www.cs.ubc.ca/~yanpeng/papers/NFM2015.pdf), [Isabelle AFP, ODE enclosures](https://isa-afp.org/entries/Ordinary_Differential_Equations.html) | Formal reasoning about analog models and verified continuous enclosures. | No priority for proof assistants or formal reachability. There is a major difference in trust between verified integration and the external interval front ends here. |
| [Template polyhedra and bilinear optimization](https://home.cs.colorado.edu/~srirams/papers/template-polyhedra-and-bilinear-optimization.pdf) | Searching bounds with fixed directions. | Iterating monotone lower-bound updates is not new. The particular disjunctions explain why these searches terminate with a certificate or a local obstruction. |

The three immediate predecessors are especially close. [Hold](https://github.com/dIHlHIb/sram-hold-charge-certificate) already combines nonlinear terminal charges, exponential memories and comparisons between histories. [Read](https://github.com/dIHlHIb/sram-voltage-temperature-read-window) already has moving levels, a reflected budget, reference changes, exclusion chains and clipped potentials. [Comparator](https://github.com/dIHlHIb/voltage-time-comparator-certificate) already switches independent variables and checks integer increments. None of those individual tricks is claimed here.

The contribution relative to them is the joint test with a non-strict drift rule and explicit collar, a conditional Lean proof with continuous time and resets, the exact best single-link cost for two exponential memories under all sliding windows, and a reusable switched-gate implementation. The link derivation follows from one-dimensional separation and unimodality. We did not find this exact application in the searched literature on sliding-window convolution, arrival curves and translation-bounded measures. We do not claim a new general invariance theorem or priority for the packing lemma. The practical evidence for the sharper cost alone is modest.
