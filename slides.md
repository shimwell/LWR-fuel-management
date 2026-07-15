---
marp: true
title: "In-core fuel management in LWRs: the Linear Reactivity Model"
paginate: true
math: mathjax
---

<!--
Storyboard: build from "what is reactivity" to fuel management, one point per
slide, each backed by a simulation or nuclear data. Every image slide names its
producing script in the footer. Scripts are slideNN_*.py (see
README_SIMULATIONS.md); depletion data comes from lwr_depletion.py.
Non-directive HTML comments (the NOTES blocks) are Marp presenter notes: they do
not render on the slide, but show in presenter view and export to PPTX/HTML.
-->

<style>
/* Title (h2) is pinned to the top-left of every slide. The body content is
   vertically centred in the area BELOW the title: the large top padding pushes
   the flex-centring region down past the title, so there is always a clear gap
   under the title rather than content creeping up next to it. */
section {
  font-size: 22px; padding: 108px 54px 48px 54px;
  position: relative;
  display: flex; flex-direction: column;
  justify-content: center !important;
}
h1 { font-size: 40px; }
h2 {
  font-size: 30px; margin: 0;
  position: absolute; top: 42px; left: 54px; right: 54px;
}
.cols { display: grid; grid-template-columns: 1fr 1fr; gap: 1.6rem; align-items: center; }
.cols img { display: block; margin: 0 auto; max-width: 100%; max-height: 62vh; }
footer { font-size: 18px; color: #000; opacity: 1; }
footer a { color: #000; text-decoration: underline; }
</style>

# In-core fuel management in Light Water Reactors

### The Linear Reactivity Model, built from a single fuel pin

Every step evidenced by a Monte Carlo (OpenMC) simulation or nuclear data.

Fresh fuel is highly reactive; a reactor loses that reactivity as it runs. We
build up *why* from one fuel pin, arrive at the **Linear Reactivity Model**,
and use it to manage the fuel cycle: burnup, cycle length and reactivity
control.

<!-- NOTES:
Welcome. In the next 20 minutes I'll build up in-core fuel management for a
large LWR from first principles, and land on the Linear Reactivity Model - the
simple tool engineers actually use to scope a fuel cycle. Everything on these
slides is backed by a small OpenMC model of a single fuel pin, so the numbers
are real, not just textbook formulas. The thread is: reactivity, why it falls,
the LRM, and how we use it.
-->

---

## 1. Reactivity = how far from critical

<div class="cols">
<div>

- The neutron balance in a reactor is the **effective multiplication factor** $k_{\text{eff}}$ (hereafter just k):
  **k = neutrons produced / neutrons lost**.

- **Reactivity** ($\rho$) rescales k into a distance from critical, zero when exactly critical:
  $\rho = (k-1)/k$  (in pcm, $1\ \text{pcm}=10^{-5}$).

- A power reactor sits at ρ = 0 while running; any built-in excess must be controlled, and it changes as the fuel evolves.

</div>
<div>

| k     | $\rho$     | State         | Neutron population |
|-------|------------|---------------|--------------------|
| k > 1 | $\rho$ > 0 | supercritical | growing            |
| k = 1 | $\rho$ = 0 | critical      | steady             |
| k < 1 | $\rho$ < 0 | subcritical   | dying away         |

</div>
</div>

<!-- NOTES:
A reactor is really just neutron bookkeeping: k is neutrons produced over
neutrons lost. Reactivity rho is a rescaling of k that's zero at criticality
and roughly additive, measured in pcm (hundred-thousandths) (per cent mille). The one idea to
plant now: a running reactor is held at rho = 0, but fresh fuel WANTS far more
than that. That built-in excess, and how it drains away and is managed, is the
entire story of fuel management.
-->

---

## 2. The minimal model: one UO$_2$ fuel pin

<div class="cols">
<div>

![](geometry_plots.png)

</div>
<div>

- 4% enriched UO$_2$ + Zircaloy clad + water, reflective boundaries.

- Reflective walls = an **infinite lattice** (the core interior), so k is the lattice value $k_\infty$.

- **Fresh: $k_\infty = 1.36$, $\rho \approx +26{,}000$ pcm.** Large excess.

</div>
</div>

<!-- _footer: 'produced by [slide02_geometry.py](slide02_geometry.py)' -->

<!-- NOTES:
Here's the simplest model that still has the right physics: one fuel pin -
4%-enriched UO2, Zircaloy clad, water - with reflective walls. Reflective walls
make it behave like one cell in an infinite lattice, i.e. deep in the interior
of a big core, so its multiplication factor is k-infinity. A fresh pin gives
k-infinity = 1.36, about +26,000 pcm. That's a huge excess reactivity - and
it's a genuine OpenMC eigenvalue result, not an assumption.
-->

---

## 3. Operate it: reactivity falls with time

<div class="cols">
<div>

![](reactivity_vs_time_minimal.png)

</div>
<div>

- **Deplete** the fuel: couple a Monte Carlo flux solve to the Bateman equations, ~1000 days at 30 W/gHM.

- Reactivity drops from +26,000 pcm toward zero.

- The fall is **non-linear**: fast at first, then a long slow decline.

</div>
</div>

<!-- _footer: 'produced by [slide03_reactivity_vs_time.py](slide03_reactivity_vs_time.py) (data: [lwr_depletion.py](lwr_depletion.py))' -->

<!-- NOTES:
Now we run it - deplete the fuel, coupling a Monte Carlo flux solve to the
Bateman equations for the changing isotopics, over about 1000 days. Reactivity
falls from +26,000 toward zero. The key thing to notice is the SHAPE: a sharp
drop in the first few days, then a long, gentle, almost straight decline. Those
two regimes have two different causes, which the next few slides unpack.
-->

---

## 4. The fast early drop: fission-product poisons

<div class="cols">
<div>

![](poison_atoms_vs_time.png)

</div>
<div>

- Two fission products build from zero and strongly absorb neutrons:

  - **Xe-135** (λ ~2 days)
  - **Sm-149** (λ ~weeks).

- At equilibrium they hold a **fixed ~3,400 pcm penalty**, not an ongoing decline. This is the steep early part.

</div>
</div>

<!-- _footer: 'produced by [slide04_poison_buildup.py](slide04_poison_buildup.py) (data: [lwr_depletion.py](lwr_depletion.py))' -->

<!-- NOTES:
The fast drop is fission-product poisons. Two matter: xenon-135, which saturates
in about two days, and samarium-149, over a few weeks. They build from zero to
an equilibrium level and then just sit there - so they impose a fixed penalty,
about 3,400 pcm, rather than an ongoing loss. That's why the curve drops fast
and then flattens: it's a one-time transient, not the long-term trend.
-->

---

## 5. Where do the poisons come from? Fission, then decay

<div class="cols">
<div>

![](fission_yields_poisons.png)

</div>
<div>

- Nuclide chart: each square is a nuclide fission makes

- coloured by its **independent yield**.

- Fission makes two groups (light + heavy fragments).

- Those fragments are neutron-rich, so they **beta-decay up-and-left** (N-1, Z+1) toward stability; the mass-135 and mass-149 chains end at **Xe-135** and **Sm-149**.

- The poisons are made **indirectly** (via precursors), which is why they take hours/days to build up.

</div>
</div>

<!-- _footer: 'produced by [slide05_fission_yields.py](slide05_fission_yields.py)' -->

<!-- NOTES:
Where do they come from? This is the chart of the nuclides - proton number
against neutron number - coloured by how much of each nuclide fission makes.
Fission splits uranium into two humps of neutron-rich fragments. Those fragments
beta-decay up and to the left toward stability. Crucially, fission doesn't make
the poisons directly; it makes their precursors - iodine-135, promethium-149 -
which decay INTO xenon and samarium. That decay delay is exactly why the poisons
take hours to days to build up, rather than appearing instantly.
-->

---

## 6. Why such strong poisons? Cross sections

<div class="cols">
<div>

![](cross_sections_poisons.png)

</div>
<div>

- At thermal energy (0.025 eV) one atom absorbs far more than U-235 fissions:

  - Xe-135 = 2.7 Mb
  - Sm-149 = 41 kb
  - U-235 fission = 586 b

- So tiny amounts of Xe/Sm soak up a big share of the neutrons.

</div>
</div>

<!-- _footer: 'produced by [slide06_cross_sections.py](slide06_cross_sections.py)' -->

<!-- NOTES:
Why do trace amounts of these matter so much? Their neutron-absorption cross
sections are enormous. At thermal energy, xenon-135 is 2.7 million barns -
roughly 4,500 times the U-235 fission cross section of 586 barns. Samarium is
41,000 barns. So even a tiny number of these atoms captures a large share of the
neutrons. That's the "why" behind the fixed poison penalty two slides back.
-->

---

## 7. The slow decline: fuel burnup + plutonium

<div class="cols">
<div>

![](fuel_inventory_vs_burnup.png)

</div>
<div>

- **U-235 is fissioned away** (to ~35% by end of life).

- **U-238 breeds fissile Pu-239 / Pu-241**, which take over many fissions and partly replace the lost U-235.

- Net: a slow, gentle loss (breeding offsets part of the burn).

</div>
</div>

<!-- _footer: 'produced by [slide07_fuel_inventory.py](slide07_fuel_inventory.py) (data: [lwr_depletion.py](lwr_depletion.py))' -->

<!-- NOTES:
The long, slow decline is the fuel itself changing. U-235 is fissioned away -
down to about a third of what we started with. But it's not that simple: U-238
captures neutrons and breeds fissile plutonium, Pu-239 and Pu-241, and by end of
life plutonium supplies a large fraction of the fissions. So the reactivity loss
is gentler than pure U-235 burn-out would give - breeding props it up.

The breeding paths (same capture-then-beta-decay moves as the poison chains):
  Pu-239: U-238 (n,gamma) U-239 --beta, 23 min--> Np-239 --beta, 2.4 d--> Pu-239.
  Pu-241: Pu-239 (n,gamma) Pu-240 (n,gamma) Pu-241. When Pu-239 absorbs a
  neutron it fissions ~3/4 of the time; the ~1/4 that just captures makes
  Pu-240 (not fissile), and a further capture makes Pu-241 (fissile again).
Note the odd/even alternation: odd-N actinides (Pu-239, Pu-241) are fissile
because the incoming neutron completes a pair and the extra binding drives
fission - same pairing argument as the Xe-135 cross-section. Timescales:
Pu-239 appears within days of startup; Pu-241 needs two successive captures,
so it only becomes significant late in the cycle.
-->

---

## 8. So a single batch is NOT a straight line

<div class="cols">
<div>

![](reactivity_causes.png)

</div>
<div>

- Versus a straight line (fit to the early burn), the real curve:

  - dips fast at the start (Xe/Sm poisons),

  - bows up later (Pu-239 props it up, slope shallows).

- Bottom panel: the causes behind each.

</div>
</div>

<!-- _footer: 'produced by [slide08_not_linear.py](slide08_not_linear.py) (data: [lwr_depletion.py](lwr_depletion.py))' -->

<!-- NOTES:
Putting the two effects together: strictly, a single batch is NOT a straight
line. Against a straight-line fit, the real curve dips below early - that's the
poisons - and bows above later - that's plutonium shallowing the slope. The
bottom panel shows the drivers lined up in time: poisons saturating, then
plutonium growing. So we should be honest that it's curved. And yet...
-->

---

## 9. But over the cycle it is nearly linear: the LRM

<div class="cols">
<div>

![](reactivity_vs_burnup_LRM.png)

</div>
<div>

- Drop the startup transient: reactivity then falls close to a straight line.

- $\rho(t) \approx \rho_0 - A\,t$, with $\rho_0\approx 23{,}000$ pcm,
  $A\approx 21$ pcm/day.

- The **Linear Reactivity Model**: approximate but useful; hits zero at
  ~1076 days ($\approx 32$ MWd/kg).

</div>
</div>

<!-- _footer: 'produced by [slide09_lrm.py](slide09_lrm.py) (data: [lwr_depletion.py](lwr_depletion.py))' -->

<!-- NOTES:
...once you drop the startup transient, the rest is remarkably straight. This is
the Linear Reactivity Model: reactivity falls linearly with time, or equivalently
burnup - just an intercept rho-nought (~23,000 pcm) and a slope A (~21 pcm per
day). It's an approximation, but a very good one, and it's the workhorse of
fuel-cycle design. The line crosses zero at about 1076 days, or 32 MWd/kg -
that's how far a single batch of this fuel could go on its own. This slide is the
hinge of the whole talk.

How to read the curve (likely audience question): it shows the EXCESS reactivity
that control must cancel, not the operating state. The reactor runs at rho = 0
throughout - soluble boron, rods and burnable poisons insert exactly the negative
reactivity the curve shows. The zero-crossing is where that requirement hits
zero: boron ~0 ppm, rods out, nothing left to withdraw - end of life. And burn
rate is set by POWER, not reactivity: at 30 W/gHM the fuel burns at the same
rate whether the suppressed excess is 20,000 pcm or 200. Caveat: we deplete
without the control absorbers actually present; real control history shifts the
spectrum and Pu buildup slightly, moving the zero-crossing a little, not
qualitatively.
-->

---

## 10. Managing it: the critical boron letdown

<div class="cols">
<div>

![](boron_letdown.png)

</div>
<div>

- **Left:** the fuel alone always wants to run supercritical (red).

- Soluble **boron** cancels that excess so the **net ρ = 0** (blue) - the reactor stays
  critical. 

- The shaded gap is what boron holds down.

- **Right:** the boron needed, from **~4,900 ppm** fresh to **~0 at end of cycle** -> no hold-down left, so **refuel**.

- ~4,900 ppm is impractically high: real cores also use burnable poisons and control rods (boron alone is limited to ~1,800 ppm).

</div>
</div>

<!-- _footer: 'produced by [slide10_boron_letdown.py](slide10_boron_letdown.py) (data: [lwr_depletion.py](lwr_depletion.py))' -->

<!-- NOTES:
First practical consequence: that big excess has to be held down so the NET
reactivity stays at zero. One lever is soluble boron in the coolant. Left panel:
the fuel alone (red) wants to run supercritical; boron cancels the excess so the
net (blue) sits at zero. Right panel: the boron you need falls with burnup and
reaches zero at end of cycle - that's your refuel signal. Our toy pin needs
~4,900 ppm, which is impractically high; that's exactly why real plants also use
burnable poisons and control rods, keeping soluble boron under ~1,800 ppm.
-->

---

## 11. The fuel, in 3D

<div class="cols">
<div>

![](geometry_3d.png)

</div>
<div>

- So far, one reactivity number for the whole lattice.

- But a real core is **finite and 3D** *where* the fuel sits matters too.

- Fuel is thousands of thin **rods** in water; the water **moderates** (slows neutrons to thermal energies, where they fission efficiently).

- A real core has **~50,000** rods; a finite chunk of them leaks at its edges.

</div>
</div>

<!-- _footer: 'produced by [slide11_geometry_3d.py](slide11_geometry_3d.py)' -->

<!-- NOTES:
Change of gear. So far we've used a single number for the whole lattice. But a
real core is finite and three-dimensional, so WHERE the fuel sits matters too.
Physically it's tens of thousands of thin rods standing in water - and the water
is the moderator, slowing neutrons to thermal energies where they fission
efficiently. A real core is around 50,000 rods; any finite chunk leaks neutrons
at its edges, which is the next slide.
-->

---

## 12. Reactivity also varies with location

<div class="cols">
<div>

![](assembly_mesh_maps.png)

</div>
<div>

- A finite assembly leaks at its edges.

- Power (a mesh tally) peaks where leakage is lowest.

- A geometry/leakage effect; the lattice $k_\infty$ is the same everywhere.

- Real cores are huge, so they barely leak.

</div>
</div>

<!-- _footer: 'produced by [slide12_assembly_mesh.py](slide12_assembly_mesh.py)' -->

<!-- NOTES:
Here's a finite assembly with a mesh tally of the power. Because neutrons leak at
the edges, power peaks where leakage is lowest: a radial dome across the face,
and an axial cosine up the height (the vertical slice on the right). Important:
this is a geometry and leakage effect - the material k-infinity is the same in
every pin. Real cores are huge so they barely leak. The reason this matters for
fuel management: it means different rods burn at different rates, which is
the next slide.
-->

---

## 13. So rods burn at different rates

<div class="cols">
<div>

![](shuffle_burnup_map.png)

</div>
<div>

- The domed power shape, integrated over time, becomes a **domed burnup map**: each circle is one rod, coloured by U-235 consumed after 300 days.

- **Centre: ~41% burnt. Corner: ~2%.** Same fuel, same day, position alone sets the burn rate.

- That differential is an opportunity: swap the highlighted rods and the under-burnt corner fuel moves to where the flux is **shuffling**.

</div>
</div>

<!-- _footer: 'produced by [slide13_shuffle.py](slide13_shuffle.py)' -->

<!-- NOTES:
The power dome from the last slide, left to run for 300 days, turns into this
burnup map: the centre rod has used about 41% of its U-235 while the corner rod
has used barely 2%. Same fuel, loaded the same day - the position alone set the
burn rate. That spread is not a problem, it's an opportunity: the corner rods
still hold nearly fresh fuel. The two highlighted rods - most burnt at the
centre, least burnt at the corner - are exactly the pair we swap on the next
slide.
-->

---

## 14. Fuel management (1): shuffle one rod

<div class="cols">
<div>

![](reactivity_shuffle.png)

</div>
<div>

- 21x21 assembly; each rod burns at its own rate (centre fastest).

- Swap the most-burnt rod with the least-burnt: a small **+438 pcm** step.

- **Transient**: rearranging adds no fuel, so it decays back within days.

</div>
</div>

<!-- _footer: 'produced by [slide13_shuffle.py](slide13_shuffle.py) (N_SWAP=1)' -->

<!-- NOTES:
In-core fuel management move number one: shuffling. In this 21-by-21 assembly the
centre rods burn fastest. If we swap the most-burnt rod with the least-burnt one,
moving fresher fuel into the high-importance centre, reactivity ticks up - about
+438 pcm. But notice it's transient: we didn't add any fuel, we just moved it, so
within days it relaxes back. Rearranging alone can't buy lasting reactivity.
-->

---

## 15. Scaling up: the 9-for-9 swap plan

<div class="cols">
<div>

![](shuffle_burnup_map_9rod.png)

</div>
<div>

- One rod barely moved the needle, so shuffle **groups**: the **9 most-burnt** rods (cyan, centre) trade places with the **9 least-burnt** (green, corners).

- Same burnup map as before, only the swap list has grown.

- Moves a much larger share of the fresh fuel into the high-flux centre; the reactivity payoff is the next slide.

</div>
</div>

<!-- _footer: 'produced by [slide13_shuffle.py](slide13_shuffle.py) (N_SWAP=9)' -->

<!-- NOTES:
Here's the plan for a bigger shuffle, on the same 300-day burnup map. Instead of
one-for-one, we take the nine most-burnt rods - cyan circles, clustered at the
centre - and swap them with the nine least-burnt - green circles, out in the
corners. The map is identical to the one-rod slide; all that's changed is the
swap list. Nine rods is a much larger slice of the assembly's fresh inventory
moving into the high-importance centre, so we should expect a much larger
reactivity step - and that's exactly what the next slide shows.
-->

---

## 16. Fuel management (2): shuffle many rods

<div class="cols">
<div>

![](reactivity_shuffle_9rod.png)

</div>
<div>

- Swap the **9** most-burnt rods with the **9** least-burnt.

- Bigger step, **+3,742 pcm**, and a lasting benefit (~+1,000 pcm) survives the transient.

- Bigger reshuffle -> bigger, more persistent gain.

</div>
</div>

<!-- _footer: 'produced by [slide13_shuffle.py](slide13_shuffle.py) (N_SWAP=9)' -->

<!-- NOTES:
Scale it up - swap nine rods for nine - and the step is bigger, about +3,700 pcm,
and now a portion, roughly +1,000 pcm, actually persists. So a bigger reshuffle
gives a bigger and more durable gain. But it's still fundamentally about
redistributing what's already there. For a real, lasting boost we need new fuel -
that's the next slide.
-->

---

## 17. The lasting boost: fresh fuel (reload)

<div class="cols">
<div>

![](reactivity_reload.png)

</div>
<div>

- Replace the most-burnt **third** of the rods with **fresh** fuel

  - reactivity jumps **~+22,000 pcm** and stays **above** the old trend (dotted)

  - a *lasting* boost, unlike the shuffle's transient.

- New **fissile material** is what resets reactivity to start each cycle.

- With the LRM this sets the n-batch discharge burnup
  $B_n = B_1\,\tfrac{2n}{n+1}$ (3-batch $\approx 48$ MWd/kg).

</div>
</div>

<!-- _footer: 'produced by [slide17_reload.py](slide17_reload.py)' -->

<!-- NOTES:
The lasting boost comes from fresh fuel. Here we deplete, then replace the
most-burnt third of the rods with brand-new fuel - a batch reload. Reactivity
jumps about +22,000 pcm and, crucially, stays ABOVE the old trend line (dotted),
because we added new fissile material rather than moving old fuel around. That's
what resets reactivity to start each new cycle. And with the LRM, replacing a
fraction of the core each time gives the classic n-batch discharge burnup
formula - a 3-batch scheme reaches about 48 MWd/kg.
-->

---

## 18. The equilibrium cycle: repeat every reload

<div class="cols">
<div>

![](reactivity_sawtooth.png)

</div>
<div>

- Do this every cycle: reactivity declines to zero, then a reload (discharge the oldest batch, add fresh) jumps it back up - a **sawtooth**.

- From an all-fresh core it converges to a repeating **equilibrium cycle**.

- Averaging n staggered batches gives a **smaller swing** and a **higher discharge burnup** (3-batch: 1.5x single).

- Only ~1/n of the core is fresh at a time, so the startup dip is **diluted** and the average declines in the smooth, near-straight way **the LRM assumes** — management makes the model true.

</div>
</div>

<!-- _footer: 'produced by [slide18_sawtooth.py](slide18_sawtooth.py) (data: lwr_depletion.py)' -->

<!-- NOTES:
Repeat that reload every cycle and you get the reactivity sawtooth: reactivity
declines to zero, you discharge the oldest batch and add fresh, it jumps back up,
and it declines again. Starting from an all-fresh core, successive cycles
converge to a repeating equilibrium cycle - about 540 days here. The grey lines
are the individual staggered batches whose average IS the sawtooth. Two payoffs
of running more batches: a smaller reactivity swing per cycle, and a higher
discharge burnup - 3-batch reaches 1.5 times the single-batch limit. And one
more, which ties back to the LRM: only about one-nth of the core is fresh at a
time, so the xenon startup dip is diluted, and averaging staggered batches
smooths the bumps of any single batch. The equilibrium core declines in the
smooth, repeatable, near-straight way the Linear Reactivity Model assumes - the
model isn't just convenient, the fuel management actively makes it true.
-->

---

## 19. Using the LRM: designing the fuel cycle

<div class="cols">
<div>

![](reactivity_design.png)

</div>
<div>

The one straight line becomes a **design tool**. For an n-batch reload:

- **target burnup** $B_n = B_1\tfrac{2n}{n+1}$ (fuel economy),
- **cycle length** $T_n = T_1\tfrac{2}{n+1}$ (how often to refuel),
- **control** $\rho_{\text{BOC}} = \tfrac{2\rho_0}{n+1}$ (excess to hold down).

More batches -> more burnup and less BOC excess, but shorter cycles.
**Enrichment** sets $\rho_0$ and $B_1$, scaling all three. Real PWRs: 3-4
batches, ~50 MWd/kg, ~18-24 month cycles.

</div>
</div>

<!-- _footer: 'produced by [slide19_lrm_design.py](slide19_lrm_design.py) (data: lwr_depletion.py)' -->

<!-- NOTES:
This is the payoff and the focus of the talk: the LRM as a design tool. From just
the intercept and slope, three quantities follow analytically as you vary the
number of batches. Discharge burnup rises toward twice the single-batch limit -
that's fuel economy. Cycle length falls - you refuel more often. And the
start-of-cycle excess to control drops - easier reactivity management. So more
batches is better on burnup and control, but costs you cycle length. Enrichment
sets the intercept and B1, scaling all three, giving the other design knob. Real
PWRs land at 3 to 4 batches, ~50 MWd/kg, 18-24 month cycles - which this simple
model reproduces. One straight line, fit once, lets you trade off the fuel-cycle
objectives.
-->

---

## Summary

1. Reactivity ρ = (k-1)/k; fresh LWR fuel starts ~+26,000 pcm.

2. It falls: **poisons** (fast, from huge Xe/Sm cross sections) then **burnup** (slow, softened by Pu breeding).

3. A single batch is **not** linear, but over the cycle the **LRM** ($\rho = \rho_0 - A\,B$) is a good straight-line approximation.

4. Managed by **control** (boronation, control rods, burnable poisons), **shuffling**, and **reloading** 

5. Refuelling an LWR means a **shutdown outage** (open the pressure vessel), so cycles can't be too short — batches and enrichment must buy 12–24 months at a time.

6. The **LRM is the design tool**: number of batches and enrichment set the discharge burnup, cycle length and BOC control margin.

*All numbers from OpenMC depletion of a minimal UO$_2$ model + ENDF/B-VIII.1 data.*

<!-- NOTES:
To recap the arc: reactivity is how far from critical; fresh fuel has a big
excess. It drains away - fast from poisons, slowly from burnup softened by
plutonium. A single batch is curved, but over the cycle the Linear Reactivity
Model is an excellent straight-line fit. We manage the excess with control,
shuffling and reload, which settles into the equilibrium sawtooth. And remember
why the cycle is shaped this way at all: an LWR can only be refuelled shut
down, with the vessel open - a weeks-long outage - so the whole design must buy
12 to 24 months of operation per reload. That's why we tolerate a big initial
excess and all the control machinery. And the LRM
itself is the design tool: pick the number of batches and the enrichment to hit
your targets for burnup, cycle length and reactivity control. Simple line, real
leverage. Thank you - happy to take questions.
-->
