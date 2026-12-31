# Decision records

Internal justification for choices the pipeline makes on your behalf. Each
records what was decided, why, what the alternative costs, and how the decision
should be revisited per dataset rather than inherited.

---

## DR-001 — Imprecise date handling: `interval` for CDV, decided per dataset thereafter

**Status:** accepted
**Applies to:** `dates.imprecise_date_policy`
**Decided by:** `wildphylo.datepolicy`, run per dataset

### Decision

CDV clade 3 moves to `interval`. Other datasets are decided by the rule below,
not by inheriting this choice.

### Why this is not a global default

The usual advice is "use interval sampling when dates are imprecise". That is
correct in principle and unhelpful in practice, because interval sampling costs
chain length and mixing, and on many datasets it changes nothing. The honest
question is not *is midpoint imperfect* — it always is — but *can this
alignment tell the difference*.

Midpoint fails in two unrelated ways, which need separate tests because a
dataset can have one without the other.

#### Failure mode 1 — bias

Midpoint assumes true collection dates are uniform within the year. Wildlife
sampling rarely is: carcass recovery, outbreak response and field-season effort
all cluster seasonally. If real dates concentrate in autumn, every year-only tip
is placed months too early. That error is **directional**, so it does not
average out across tips — it accumulates into the rate and the TMRCA.

Testable, because the subset that *does* carry day-precision dates samples the
same seasonal process. Rayleigh test for circular uniformity on their
within-year positions.

**Measured on CDV clade 3** (n = 36 precise-dated tips):

| Quantity | Value |
|---|---|
| Rayleigh R | 0.274 |
| Rayleigh p | 0.067 |
| Mean within-year position | 0.541 |
| Implied systematic shift | **+0.041 yr (~15 days)** |

Non-significant, and the shift is small. The month histogram shows why: the
distribution is **bimodal** — a December–April peak and a June–July hole,
consistent with CDV outbreak seasonality in raccoons. Two modes roughly six
months apart largely cancel at the midpoint. So CDV sampling is genuinely
seasonal but *not* midpoint-biasing, and the bias test correctly returns null.

This is deliberate behaviour, not a miss: the test asks about bias, not about
seasonality. A unimodal autumn season would fire it.

#### Failure mode 2 — false precision

Even with zero bias, midpoint asserts a date the data did not supply. Whether
that matters depends on whether the alignment could have resolved it:

```
lambda      = clock_rate x alignment_length     substitutions per genome per year
resolvable  = lambda x window_width             substitutions across the window
```

- `resolvable << 1` — no amount of sequence data distinguishes January from
  December. The tip date is unidentifiable, and interval sampling adds a
  badly-mixing parameter for nothing. **Use midpoint.**
- `resolvable >~ 1` — the alignment carries roughly a substitution's worth of
  signal across the window. Midpoint discards it *and* reports a rate HPD
  narrower than the data support. **Use interval.**

**Measured on CDV clade 3:**

```
lambda     = 8.54e-4 x 1824  = 1.56 subs/genome/year
resolvable = 1.56 x 1.0 yr   = 1.56 substitutions
```

Comfortably above 1. This is what decides CDV, not the bias test.

### The decision rule, in order

1. No imprecise tips → `midpoint`, trivially.
2. Imprecise tips < 10% and no seasonal bias → `midpoint`; the choice has no
   leverage.
3. Significant seasonal bias with |shift| > 0.08 yr → `interval`, regardless of
   resolvability. A directional error propagates into the rate.
4. `resolvable` < 0.3 → `midpoint`. Tip dates are unidentifiable.
5. `resolvable` >= 1.0 and >= 10% imprecise → `interval`.
6. Anything between → `interval`, marginal confidence. Rationale: interval's
   failure mode is intervals that are too wide, which is visible. Midpoint's
   is intervals that are too narrow, which is not.

### Pitfalls, for citation in methods

**`midpoint`**
- Understates uncertainty in rate and TMRCA; HPDs are too narrow.
- Directionally biased under unimodal seasonal sampling.
- Cheap, stable, and comparable with most published analyses.

**`interval`**
- Wider, more honest HPDs.
- More parameters; needs longer chains. **ESS must be checked on the sampled
  tip heights, not just on the rate** — enforced by
  `preflight.check_convergence`, which warns if `interval` is set and no
  tip-height ESS appears in the log.
- Tip-date operators interact badly with strict clocks on shallow trees; mixing
  can collapse. CDV uses a relaxed lognormal clock, so this is not a concern
  here.
- **Not comparable with a previously published midpoint analysis.** This
  matters for you specifically: moving clade 3 to `interval` will likely widen
  the TMRCA HPD beyond the published 1962–1985. That is an improvement in
  honesty, not a new finding, and should be described as such.

**`exclude`**
- Only defensible when imprecise tips are a small minority *and* dropping them
  does not gut a host group or a time period. Almost never right for
  GenBank-derived wildlife datasets, where the imprecise tips are usually the
  **old** ones carrying the temporal span. For CDV, excluding year-only dates
  would remove 126 of 162 sequences including most of the pre-2010 record —
  collapsing the very span the TMRCA depends on.

### Known weakness of the bias test

It assumes date precision is **missing at random**. If the precise dates came
disproportionately from one submitter or one field season, the test describes
that subset rather than the sampling process. `n_precise` is always reported and
the caveat is always attached — `test_missing_at_random_caveat_always_present_when_bias_tested`
pins that it can never go silent.

For CDV, 36 of 162 precise dates is a thin basis. Worth checking whether they
cluster by submitting lab before leaning hard on the null result.

### How to revisit per run

The workflow runs `datepolicy.recommend()` after the ML tree exists (so a
measured root-to-tip slope is available) and writes its full reasoning to
`builds/<pathogen>/<date>/temporal/date_policy.json`. If the recommendation
disagrees with the config, the run warns rather than silently overriding —
the config is your declared intent, and the pipeline's job is to tell you when
the data disagrees with it, not to quietly win the argument.

---

## DR-001a — sampled tip dates must be BOUNDED, not merely sampled

**Status:** accepted, after a bug
**Applies to:** `imprecise_date_policy: interval`

The first implementation emitted a bare BEAST `TipDatesRandomWalker` with a
fixed `windowSize` and a taxon set, and nothing else. That operator moves a
tip's date by up to the window size on every proposal, with **no bound** — over
a long chain a year-only date can drift years away from the year actually
recorded. That is worse than a midpoint, because a midpoint is at least wrong
in a known, bounded way.

It was caught by BEAST's own operator tuning on a real run. After 10^6 states
the operator reported:

```
TipDatesRandomWalker   windowSize 1.0   Pr(acc) 0.619
    Try setting window size to about 24.177
```

A 24-year proposal window for tips whose recorded uncertainty is half a year is
only sensible if the parameter is unconstrained. Nothing in the likelihood was
holding those dates near their records.

**The fix.** Each sampled tip now gets its own `MRCAPrior` over a single-taxon
set with a `Uniform` distribution bounded by that tip's window. Heights are
measured back from the most recent sample, so a date *d* with uncertainty *u*
becomes a height in [mrsd − (d+u), mrsd − (d−u)], clamped at zero. The proposal
window tracks the uncertainty rather than being left to the tuner, since a
proposal much larger than the bound just wastes steps being rejected at the
boundary.

Verified on a 30-tip fixture with half year-only and half day-precision dates:
15 bounded priors, each spanning exactly 1.0 year, window 0.5, and the
day-precision tips untouched.

**Lesson worth keeping.** "Sampled within its uncertainty window" is a claim
about a constraint, and emitting an operator is not the same as imposing one.
The generated XML was well-formed, parsed in BEAST, and ran — it simply did not
do what the config said. Only the operator-tuning report gave it away.

---

## DR-002 — Discrete-trait states are declared, not emergent

**Status:** accepted
**Applies to:** `hosts.dta_states`, `hosts.dta_other`

### Decision

The collapse from host groups to trait states is an explicit map in config.
Groups absent from the map are excluded (`dta_other: null`) or pooled into a
named state.

Amendment 2026-12-15: "excluded" is not possible in a BEAST trait set, which
cannot omit a tip, and entering the tip as `?` makes it ambiguous over every
state. With `dta_other: null`, `beast xml` now stops and names the unmapped
groups. A named `dta_other` still pools them.

### Why

The host table defines 12 functional groups. Under a symmetric model that is
`12 x 11 / 2 = 66` transition rates. The published clade-3 run used 5 states —
but that number was an emergent consequence of which sequences landed in the
subset, not a decision anyone made and could defend.

The arithmetic predicts the published outcome. 66 rates against 162 tips is
roughly 2.5 tips per rate; a workable rule of thumb wants an order of magnitude
more tips than rates. Below that, most rates come back indistinguishable from
the mean and the root state stays unresolved — which is precisely what the
README reports: eight of ten rates not individually distinguishable, root state
p = 0.25.

`preflight.check_trait_states` now computes the rate count before the run and
warns when it exceeds tips/10.

### A consequence that follows

Collapsing can *fix* a thin state rather than merely hiding it: two groups of
n=2 and n=7 mapped to one state give 9, above `min_group_size`. Thinness is
therefore evaluated **after** collapsing, not before, or the pipeline would
warn about a problem the map already solved. Pinned by
`test_thinness_is_judged_after_collapsing_not_before`.

This record first used `domestic_cat` (n=2) and `wild_felid` (n=7) collapsing
to `felid` as the example. That collapse never happened: the CDV host table
files domestic cat under `other`, so `domestic_cat` is not a group any rule
produces and the mapping never fired. `validate` now warns on a `dta_states`
key the host table cannot produce, which is how it was found.

### Pitfall

A collapse is a scientific claim: it asserts those hosts are epidemiologically
interchangeable for this pathogen. Pooling domestic with free-ranging felids
would say captive and wild animals play the same role in transmission —
defensible for captive outbreak clusters, much less so if the question becomes
about free-ranging felids specifically. The map makes that claim visible and
reviewable, which is the point. It also makes the *absence* of a claim visible:
the CDV map now leaves `ailurid` unmapped, so the red panda sequence enters the
trait as `?` instead of being counted as a felid, which is what the published
run did.

---

## DR-003 — Snakemake over Nextflow

**Status:** accepted, reversible

Your scripts are Python and pass state through DataFrames. Snakemake keeps that
in one language and one process model. More decisively, its `checkpoint`
mechanism directly expresses the thing this pipeline most needs: a gate that
decides **at runtime** whether the expensive Bayesian branch is scheduled at
all. Verified — the dry run schedules 8 jobs, because nothing past the temporal
gate is planned until the gate resolves.

Nextflow would be the better call on a shared HPC scheduler or across multiple
languages. Revisit if either becomes true.

---

## DR-004 — Rebuilds are cron-triggered but accession-gated

**Status:** accepted
**Applies to:** `nextstrain.update.trigger`

Cron fires on schedule; the build proceeds only if GenBank has at least
`min_new_accessions` new records. Re-analysing an unchanged dataset burns days
of compute and produces a second, confusingly-dated copy of the same result.

`max_new_accessions` is the other half. A large jump is as suspicious as none —
it usually means the query changed or a bulk submission landed, both of which
warrant eyes before compute. A **negative** delta is a hard error:
GenBank rarely withdraws records, so a shrinking dataset is a query bug or a
truncated download, not a finding.

---

## DR-005 — Date policy is per-segment, not per-pathogen

**Status:** accepted
**Applies to:** `loci[].imprecise_date_policy`

### Decision

For segmented pathogens the date policy is set per locus. The pathogen-level
`dates.imprecise_date_policy` is a fallback only.

### Why

Running the DR-001 rule across all ten BTV segments, with published rates and
RefSeq segment lengths, gives different answers within the same virus:

| Seg | Protein | nt | λ (subs/genome/yr) | resolvable | policy |
|---|---|---|---|---|---|
| 1 | VP1 | 3944 | 1.97 | 1.97 | interval, strong |
| 2 | VP2 | 2926 | 1.46 | 1.46 | interval, strong |
| 3 | VP3 | 2772 | 1.39 | 1.39 | interval, strong |
| 4 | VP4 | 1981 | 0.99 | 0.99 | interval, marginal |
| 6 | VP5 | 1638 | 0.82 | 0.82 | interval, marginal |
| 7 | VP7 | 1156 | 0.58 | 0.58 | interval, marginal |
| 10 | NS3 | 822 | 0.35 | 0.35 | interval, marginal |
| — | CDV H | 1824 | 1.56 | 1.56 | interval, strong |

Segment length varies nearly fivefold, and rate varies too, so λ spans an order
of magnitude within one genome. Seg-10 at 0.35 sits just above the `midpoint`
floor of 0.3 — the shortest segment can barely resolve within-year timing at
all. A single pathogen-level policy would be wrong for most of the genome.

### Pitfall

`interval / marginal` on Seg-10 means the tip-date parameters may not mix.
`preflight.check_convergence` already warns when `interval` is set and no
tip-height ESS appears in the log. If Seg-10's tip heights come back with poor
ESS, drop that segment to `midpoint` and record it — a badly-mixing sampled
parameter is worse than an acknowledged approximation.

---

## DR-006 — The vector is annotated, not treated as a host state

**Status:** accepted
**Applies to:** `hosts.vector_policy`

### Decision

BTV sequences derived from *Culicoides* are retained in the phylogeny and the
metadata, but excluded from the discrete-trait host analysis. Default
`annotate`.

### Why

Every BTV host-to-host transition physically passes through a midge, so the
vector is not a host state in the sense that sheep or white-tailed deer are. A
midge sequence records **where the virus was sampled**, not where the lineage is
maintained. Treating `vector` as a discrete state would make every transition
rate into and out of it a description of entomological surveillance effort
rather than of transmission.

Alternatives and their costs:

- `exclude` — drops real data. Vector sequences are often the only evidence of
  local circulation in a region with no ruminant sampling, so discarding them
  loses geographic signal.
- `state` — simple, and the rates are uninterpretable.
- `annotate` — sequences inform tree topology and branch lengths, but
  contribute no host transitions they cannot speak to.

### Pitfall

`annotate` is not free either. Vector-derived tips still affect the coalescent
and the clock, and if vector sampling is concentrated in one country or one
season it will skew the tree even while contributing no trait states. Report the
count of vector-derived tips alongside the host composition.

### Note for CDV

This has no CDV analogue — direct transmission means the host label *is* the
maintenance host. The distinction only appears with a vector-borne pathogen,
which is part of why BTV was worth doing second.

---

## DR-007 — Segment congruence is a gate, not a diagnostic

**Status:** accepted
**Applies to:** `segments.concatenate`, `segments.congruence_gate`

### Decision

`concatenate: never` for BTV. The congruence screen runs regardless, and
`concatenate: always` combined with `virus.reassortment_expected: true` is a
**config error**, not a warning.

### Why

Three separate failures follow from concatenating reassorting segments:

1. The concatenated tree matches no segment's actual ancestry — it averages
   over conflicting histories.
2. Segments have genuinely different TMRCAs. BTV Seg-10's diversity is much
   younger than Seg-6's; one clock on a concatenate misdates both.
3. **The one that matters most here.** A reassortant taxon sits among different
   relatives depending on the segment. In a discrete-trait host analysis, that
   single taxon generates a host transition in every segment tree where its
   placement moved — and the transition reflects reassortment, not
   transmission. Given that host-jump inference is the whole point of this
   pipeline, an undetected reassortant is not a minor artefact; it is a false
   positive in the primary result.

`segments.py` therefore does two things pairwise RF alone cannot: it decides
whether concatenation is legitimate, and it **localises** incongruence to
individual taxa via neighbour-set instability, so those tips can be dropped from
the trait analysis. `exclude_reassortants_from_dta: true` is the default.

### Pitfalls

- Robinson-Foulds is blunt: it weights a poorly-supported rearrangement the
  same as a well-supported one. `collapse_support: 70` ignores weak splits
  before comparing, and the threshold is always reported, because RF is
  sensitive to it.
- Short segments lose resolution rather than gaining real conflict. Seg-10 at
  822 nt will look more incongruent than it is.
- This is a **screen, not a test**. A formal treatment needs a
  coalescent-with-reassortment model. What this prevents is a naive
  concatenated analysis running unnoticed, which is the common failure.

### Test-design note

The first version of the congruence tests used six-taxon trees, which have only
three informative splits — so even a complete clade swap topped out at RF 0.33,
below the 0.40 decoupling threshold. Tests were rewritten on twelve taxa. Had
the fixtures been left small, the fix would have been to lower the threshold,
which would have been wrong for real data. Worth remembering: a failing test on
a toy fixture is sometimes telling you the fixture is unrealistic, not that the
threshold is.

---

## DR-008 — Asymmetric trait rates for CDV, and the trait block is generated, not clicked

**Status:** accepted
**Applies to:** `beast.discrete_trait.symmetric`, `lib/beastxml.trait_blocks`

### Decision

`symmetric: false` for the CDV host-group trait, with BSSVS on. The trait block
is emitted by `wildphylo beast xml` from the config, not added by hand in
BEAUti.

### Why asymmetric

CDV host roles in the America-2 lineage are not reciprocal. Procyonids are the
plausible maintenance population in North America — dense, peridomestic,
continuously infected. Large felids are close to pure dead ends: they are
infected, frequently die, and sustained felid-to-felid transmission is not
evidenced. Mustelids differ by setting, dead-end in the wild but capable of
sustained chains in farmed mink. Domestic dogs are historically a source and,
in a well-vaccinated population, increasingly a sink.

A symmetric matrix asserts rate(felid→procyonid) = rate(procyonid→felid). For a
dead-end host that is not a simplification but a false constraint: the model
cannot set one direction near zero, so it splits the difference — depressing the
true incoming rate and inventing an outgoing one. Those phantom rates propagate
into ancestral state reconstruction, and the result is inferred transmission out
of tigers.

Directionality is also the question the symmetric CDV analysis left open. A
symmetric model can establish that a clade is wildlife-associated; it cannot
say which way anything flows.

### What it costs

20 rates instead of 10, from 65 tips — 3.2 tips per rate. `07` prints that
ratio as a warning whenever it falls below 10. Most rates will not be
identified. Two mitigations, both decided before seeing results:

1. **BSSVS is mandatory here.** Unsupported rates are switched off rather than
   fitted. `bssvs: false` with `symmetric: false` is a combination to avoid.
2. **Reporting rule, pre-committed:** only rates with decisive Bayes factor
   support (BF > 3) are reported as supported. Everything else is stated as
   unidentified, not as absent. With roughly two felid introduction events in
   this alignment, no felid rate is expected to reach support in either
   direction — and "no information" is the correct finding, not a failed run.
3. **A two-state companion** (`cdv-1200-dogwild.yaml`): domestic dog vs wild,
   asymmetric, BSSVS off. Two rates from 65 tips answers the headline question
   with power the five-state model does not have. The five-state run supplies
   finer structure with honest uncertainty.

### Why generated rather than clicked

The trait was previously added in BEAUti by hand. That left the model actually
run recorded in neither the config nor git — and the config said `symmetric:
true` while the instructions printed by `07` said to select asymmetric, with no
way to tell afterwards which had been clicked. A manual step that silently
determines the primary result is exactly what the gate architecture exists to
remove.

### Pitfalls

- **Class paths.** BEAST_CLASSIC moved from `beast.evolution.*` to
  `beastclassic.evolution.*` for BEAST 2.7, so every tutorial written before
  2022 gives paths that fail to load. `SVSGeneralSubstitutionModel` and
  `RobustEigenSystem` are both in `beastclassic`, not `BEAST.base` — verified
  against the installed package's own `examples/testDiscreteSmall.xml` and
  source jar, not from documentation. They are isolated as constants at the top
  of the trait section of `lib/beastxml.py`.
- **Asymmetric destabilises the eigen-decomposition** and the run dies at
  startup with `Start likelihood: -Infinity`. `RobustEigenSystem` is applied
  automatically whenever `symmetric: false`.
- **The Poisson prior on non-zero rates can itself return -Infinity** at the
  start state. `offset = n_states - 1` is the minimum number of rates that can
  connect every state; lambda defaults to ln(2). If a run still refuses to
  start, raise `poisson_lambda`, or substitute `TransitionMatrixPrior`, which
  is what the BEAST_CLASSIC example uses in place of a Poisson.
- **Unmapped host groups become `?`,** ambiguous across all states, rather than
  being assigned to a state. `hosts.dta_states` maps host group to trait state,
  so several groups may collapse onto one; a group absent from the map has no
  declared state and inventing one would invent an observation.
- **Trait parameters mix worse than anything in a sequence-only run.** The
  50M sequence-only chains on this dataset bottomed at ESS 211 on the
  coalescent block. `chain_length: 100000000` is the floor for the trait run,
  not a generous default.

---

## DR-009 — The trait analysis is gated on whether the trait has signal at all

**Decision.** A discrete-trait analysis does not publish until a tip-label
randomisation test (Parker, Rambaut & Pybus 2008) shows that host states are
more clustered on the phylogeny than a random assignment of the same states
would be. `beast.discrete_trait.signal_gate: true` and `on_no_signal: stop` are
the defaults. `rule auspice` takes the gate's JSON as an input, so the gate
cannot be reached around rather than through.

**Why.** A DTA always returns an answer. BSSVS always selects some rates,
ancestral reconstruction always paints every internal node, and a jump counter
always produces a transition table with a largest entry. None of that is
evidence. If host labels were shuffled at random across the tips, every one of
those outputs would still appear and still look structured. So the first
question is not which transition is most common; it is whether the labels are
associated with the tree at all — and nothing in a BEAST run answers it.

This came out of the america-2 analysis, where felid→procyonid appeared as the
most common transition at 15.5%, running 5–6× against the reverse, stable
across both chains, with all five BF > 3 indicators in the empirical top six.
The state-through-time reconstruction then showed felid holding 40–41% of
lineages from 1975 to 1990 against a 15% tip share, collapsing to baseline in
1995 — immediately after the 1992.7 felid tips drop out. The whole felid
"backbone" is about two lineages, and every lineage descending from it scored
another outbound felid transition. A reproducible, well-converged, decisively
supported result that was an artefact of which tips happen to be oldest.

**What it costs.** Nothing in compute. Tip states do not enter the tree prior
the way dates do, so unlike the date-randomisation test this needs no reruns:
the labels are shuffled across the posterior trees already sampled. A thousand
permutations over a thousand trees at 65 tips runs in about twelve seconds.

**Alternatives and why not.**

- *Report the transition table with a caveat.* Caveats do not survive being
  cited. A table in a paper is read as a result regardless of the sentence
  underneath it.
- *Use BEAST's own ancestral reconstruction to assess clustering.* Circular.
  That reconstruction is the thing under suspicion. The statistics here use
  topology and tip labels only, which is also why the gate runs on a
  sequence-only `.trees` file.
- *Rely on BSSVS Bayes factors.* BSSVS selects among rates given that the trait
  model is being fitted. It has no way to express "this trait should not have
  been fitted."

**Pitfalls of what was chosen.**

- **The null construction is the thing to get right, and it is easy to get
  wrong.** The observed analysis applies one fixed labelling across the whole
  posterior, so a null replicate must be one fixed *permuted* labelling applied
  across the whole posterior, summarised by its mean. Permuting independently
  per tree and pooling the single values compares a mean against a distribution
  of single draws; the mean has far smaller variance, lands in the tail almost
  automatically, and everything comes out significant. There is a regression
  test named after this.
- **Passing does not validate transition directions.** A state whose tips are
  old and deeply placed clusters significantly and still produces outbound
  counts that are a consequence of sampling depth — which is exactly the
  america-2 case. Signal is necessary for a directional claim, not sufficient.
  Read `wildphylo beast state-through-time` alongside the gate; they answer different
  questions.
- **Failing to reject is not evidence of no structure when there is no power.**
  With fewer than five tips in a state, or fewer than twenty labelled tips
  overall, the test cannot reject whatever is true. Both conditions are
  reported explicitly rather than left for the reader to notice.
- **`?` tips are pruned, not treated as a sixth state.** The tips nobody could
  classify would cluster perfectly by construction and manufacture signal.
- **p has a floor of 1/(permutations + 1).** Davison–Hinkley; reporting p = 0
  would claim resolution the permutations do not buy. `signal_permutations`
  below 99 is warned about at config-validation time for this reason.

**How to report it.** State the three statistics, their null means and 95%
ranges, the number of permutations, and the number of labelled tips per state.
The MC column is the one that licenses state-specific claims: a transition
involving a state whose MC is not significant has no demonstrated clustering
behind it, whatever its Bayes factor.

---

## DR-010 — Transition directions are counted off the trees, never read off the BSSVS indicator vector

**Decision.** The direction of a host transition is established by walking the
sampled ancestral-state trees and comparing each node with its parent
(`wildphylo beast jumps`). The BSSVS `rateIndicator` vector is used only to say
WHICH transitions the model selected, never which way they point.

**Why.** BSSVS reports the indicators as a flat vector, and mapping index to
ordered host pair requires knowing BEAST's internal ordering of an asymmetric
rate matrix. Five states give 20 ordered pairs and 20 indices, and there is no
label on any of them. Guess the convention wrong and every direction transposes
— which does not produce an error, a warning, or an implausible number. It
produces a clean result with the biology inverted. For CDV that is the
difference between felids being a dead end and felids being a source, and
nothing downstream would catch it.

Walking the trees needs no convention. A node is procyonid, its parent is
felid, that is a felid→procyonid transition. Whichever directions dominate the
tree-walk are the real ones, and they anchor the indicator vector: once the
dominant directions are known from the trees, the indicators can be matched to
them by magnitude.

**What it costs.** Branch-level counting misses multiple changes within a
single branch, so it is a lower bound and biased against long branches. A full
Markov-jump history from BEAST's complete-history logger would count those; it
was not enabled on the america-2 run, and at 65 tips the resolution to
distinguish one change from three on a branch is not really there anyway.

**Pitfalls carried forward.**

- **Branch counts are not event counts.** A state whose tips form one old clade
  scores an outbound transition on every lineage descending from that clade's
  stem, all of them consequences of a single ancestral placement. The america-2
  felid MC of 7.71 from 10 tips (DR-009) says most felid tips are one clade, so
  the felid-outbound count is on the order of two or three independent events
  however many branches carry it.
- **Terminal branches are not corridors.** A transition on a terminal branch
  describes that one tip's own label and carries no information about onward
  transmission. `08f` reports the terminal share per transition for this
  reason; a transition that is mostly terminal is a tip census.
- **Every jump is counted at equal weight.** The trait logger as configured
  writes only the modal reconstructed state, so a node split 35/33 between two
  states contributes exactly as much as one at 95%. The parser reads
  `<tag>.prob` when present and it is simply absent here. Adding a second
  `<metadata>` reference on `TreeWithTraitLogger` would log the full
  state-probability vector and let jumps be filtered or weighted by support.
  That needs a rerun, and until then the counts discard reconstruction
  uncertainty — which runs in the same direction as the two pitfalls above,
  since the deepest nodes are both the least certain and the ones generating
  the most descendant branches.

**Retired.** `12_count_trait_jumps.py` was the first implementation of this
idea: a contingency table with directional asymmetry, 172 lines, its own
parser. `wildphylo beast jumps` does everything it did and adds the timing, the
root-state posterior, the tip census and the terminal share — all of which
exist because the count alone could not distinguish transmission from
anchoring. Two implementations of the same count, with two parsers, can
disagree about one posterior; the predecessor is removed and its reasoning is
recorded here, which is the part that was worth keeping.

---

## DR-011 — Analysis configs live in the pathogen repos; wildphylo ships the template and a smoke config

**Status:** accepted
**Applies to:** `config/pathogen/`, `tests/fixtures/configs/`

**Decision.** A pathogen's analysis config (`cdv.yaml`, `cdv-1200.yaml`,
`cdv-1200-dogwild.yaml`, `cdv-clades.yaml`) lives in that pathogen's repository
(cdv-phylodynamics for CDV), next to the builds it produced. wildphylo's
`config/pathogen/` ships `_template.yaml`, `cdv-smoke.yaml` (the pipeline's own
smoke fixture) and configs for pathogens that have no repository yet (`btv`).
The tests that need a realistic CDV config read frozen copies in
`tests/fixtures/configs/`. When BTV gets a repository its config moves there.

**Why.** docs/NEXTSTRAIN.md section 1 already makes wildphylo the
pathogen-agnostic pipeline and the pathogen repo the unit of citation. A config
is the record of what an analysis asked for: clock prior, host map, subsampling,
trait states. If it lives in the pipeline repo, a change to a published
analysis shows up as a pipeline commit, and a pipeline release cannot be tagged
without also freezing every pathogen's analysis choices. Keeping the config
beside the builds lets the DOI on the pathogen repo cite the exact inputs.

**Cost of the alternative.** Keeping all configs in wildphylo is simpler today
(one checkout, one CI dry run for every pathogen) but ties every analysis
revision to the pipeline's history, and wildphylo accumulates pathogen-specific
content in a repository meant to be pathogen-agnostic. The cost
of the chosen route is that the test fixtures are copies and can drift from the
maintained configs. That is acceptable because the fixtures only need to
validate against the current schema, which `wildphylo config validate` in CI
checks on every change.

**How to revisit.** If the fixture copies drift in ways that hide a real
incompatibility, run `wildphylo config validate` on the pathogen repos' configs
from wildphylo's CI against the development branch. If a second pathogen repo
needs the same host or lineage tables, move the shared tables into a small
package rather than copying them. Re-open this record if the pathogen repos
stop pinning a wildphylo release.

---

## DR-012 — Ornithophilic and bridge vectors are separate trait states, amending DR-006

**Status:** accepted
**Applies to:** `hosts.vector_policy`, `hosts.dta_states`
**Decided for:** EEEV. Not inherited by other vector-borne pathogens.

### Decision

For EEEV, vector-derived sequences enter the discrete-trait analysis as **two**
states rather than being annotated out: `vector_ornithophilic` (*Culiseta
melanura*, *Culiseta* spp.) and `vector_bridge` (*Coquillettidia*, *Aedes*,
*Ochlerotatus*, *Culex*). `vector_other` (family-level and unresolved mosquito
strings) stays annotated and out of the trait analysis.

DR-006 stands for BTV and remains the default for any new vector-borne
pathogen. This record is an exception argued per dataset, not a new default.

### Why

DR-006's reasoning is that a vector sequence records where the virus was
sampled, not where the lineage is maintained, so a `vector` state measures
entomological effort. That holds when the vectors are interchangeable. For EEEV
they are not. *Cs. melanura* feeds on passerines and sits inside the enzootic
cycle; *Coquillettidia* and *Aedes* feed on both birds and mammals and are the
route out of it. The difference between those two is the transmission mechanism
the build is asking about, so collapsing them to one state, or annotating both
away, removes the question rather than protecting it.

The quantities decided it. Of 577 near-complete EEEV genomes at NCBI
(2026-11-23 probe, see issue #2), 262 are *Culiseta*, 74 are bridge vectors, 58
are avian, 97 equid and 27 human. Under `annotate`, 351 of 577 tips carry no
trait state, and every inference about the enzootic cycle would rest on the 58
avian tips alone.

### What it costs

DR-006's objection applies in full and is not answered, only accepted: a rate
into `vector_ornithophilic` is partly a statement about where *Culiseta*
trapping happens. New York and Massachusetts run funded arbovirus surveillance
with *Culiseta* trapping; most of the United States does not. The 262
*Culiseta* genomes are therefore a map of surveillance programmes as much as of
the virus.

Three consequences follow and are mandatory, not optional:

- Report trapping-derived tip counts per state and per year beside any
  transition table, so a reader can see the sampling frame.
- Treat a high `temporal_signal.max_concentration` as a result about
  surveillance design, per §8 of the spec, not a caveat.
- Do not interpret the absolute rate into `vector_ornithophilic`. The
  interpretable quantities are the *contrasts*: ornithophilic against bridge,
  and avian against mammalian.

### Pitfall

The split is only as good as the host-string parsing. GenBank host values for
EEEV pools arrive as `Culiseta melanura; dev_stage; adult`, as bare binomials,
and at family level (`Culicidae`). A string that falls through to `vector_other`
is silently removed from the analysis, which is the failure mode this record is
trying to avoid. The shadowing audit on `config/host_groups_eeev.tsv` is the
check, and the unmatched-string count belongs in the review gate output.

### How to revisit

If the trait-signal gate (DR-009) passes only because the two vector states
carry it, and avian against mammalian shows no signal on its own, the result is
about mosquito surveillance rather than about the enzootic cycle. Say so.
Re-open this record if a later EEEV build adds sequences from a state with no
*Culiseta* programme and the ornithophilic rate moves materially.

---

## DR-013 — A whole-genome locus is declared as such, not as a polyprotein feature

**Status:** accepted
**Applies to:** `locus`, `wildphylo config validate`

### Decision

The `locus` block gains a `whole_genome: true` form. When set, `aliases` is not
required, extraction does not look for a named gene feature, and records are
filtered on nucleotide completeness against `coordinate_reference` instead of on
an annotated feature span. The validator's alias and CDS checks apply only to
the named-feature form.

### Why

`locus` is modelled on a named gene with GenBank aliases and a CDS span, which
suits a 1500 nt gene from a dataset where most records are partial. EEEV is
unsegmented, 11.7 kb, and the build wants complete genomes, matching Tan et al.
2018. Expressing that as the nsP1234 and structural polyprotein aliases would
work, and would be a misstatement: the two CDSs omit the 5' and 3' UTRs and the
junction region, so `provenance.json` would record a polyprotein build while the
alignment is genomic. A config that lies about what was aligned is the kind of
thing the audit trail exists to prevent.

The alternative of declaring two loci and concatenating reuses existing
machinery but invents a segmented structure for a virus that has none, and
`segments.concatenate` carries congruence semantics that do not apply.

### What it costs

A schema change and a branch in the extractor and the validator, against a
config-only change that would have shipped today. It also means two kinds of
`locus` in the same key, which is a wart; the honest version would be separate
`locus` and `genome` sections, at the price of changing every existing config.

### How to revisit

Powassan and any other unsegmented whole-genome build will take the same form.
If a third shape appears, split the key rather than adding a third flag.

---

## DR-014 — Madariaga anchors are fetched deliberately, never inherited from the EEEV query

**Status:** accepted
**Applies to:** `fetch`, `references.include_as_anchors`

### Decision

South and Central American records under taxid 11021 are excluded by geo
screen. Madariaga virus outgroup anchors are fetched as a pinned list of
accessions from taxid **1440170**, flagged as anchors: in the tree for rooting,
out of the clock calibration and out of the discrete-trait analysis.

### Why

The spec's §5 assumed taxid 11021 would return Madariaga records and proposed
retaining whatever arrived as anchors. The probe showed otherwise. Madariaga is
*Alphavirus madariaga*, taxid 1440170, a **sibling species of *Alphavirus
eastern*, not a child**, so `txid11021[Organism:exp]` already excludes its 60
records. What taxid 11021 does return is 151 legacy records with South or
Central American geography, of which **exactly one is a near-complete genome**.

So the original plan would have produced a single accidental anchor, chosen by
whichever Peruvian isolate happened to be sequenced to completion, and the
rooting of the tree would depend on it. An outgroup is a deliberate choice of
reference taxa or it is not an outgroup.

### What it costs

The anchor accessions are a hand-picked list in the config, which has to be
justified and pinned, and a reader must take the choice on trust unless the
build reports the root position with and without them. Do both.

### Pitfall

Anchors must be excluded from the root-to-tip regression as well as the clock
prior. A cross-species slope is the exact failure §5 warned about, and it will
not look wrong: it will look like a tidy line with a plausible rate.

### How to revisit

If the question becomes continental, Madariaga moves to the ingroup and this
record is superseded rather than amended, because the clock, the trait states
and the subsampling strata all change with it.

---

## DR-015 — `hosts.wild_groups` has no default: an absent key is an error, an empty list means empty

**Status:** accepted
**Applies to:** `hosts.wild_groups`, `wildphylo beast subsample`, `wildphylo config validate`

### Decision

`beast subsample` no longer carries a default wild-group set. The module-level
`DEFAULT_WILD_GROUPS` constant (CDV's eight carnivore groups) is deleted. A
config that omits `hosts.wild_groups` is a usage error, and an explicit empty
list means no host group counts as wildlife. `validate()` warns in both cases.

### Why

The constant existed as a fallback "when no config is given", and the code
around it already said in a comment that the set MUST come from config because
CDV's carnivore range is wrong for a pathogen of ruminants or rodents. The
fallback was then reached by a route the comment did not anticipate: the test
was `if configured:`, so an empty list read as unset, and
`config/pathogen/_template.yaml` ships `wild_groups: []`. Every pathogen
started from the template therefore inherited CDV's wild groups, and the only
sign was one line of stdout listing them.

What that costs a build: `stratified_sample` orders strata so wild groups are
kept first, and `summarise` reports the wild tip count. For a ruminant or
rodent pathogen, none of the real wild groups match CDV's names, so the
wild-first prioritisation silently inverts (every genuinely wild host sorts as
domestic) and the reported wild count is zero while the log names eight wild
groups. The subsample that reaches BEAST is then not the one the config asked
for, and nothing fails.

This is the repository's first rule, that nothing pathogen-specific lives in
code, violated by the repository itself. A default that is correct for exactly
one pathogen is pathogen-specific data wearing a default's clothes.

### Cost of the alternative

Keeping a default and fixing only the empty-list test would leave the same trap
for a config that omits the key, which is the more likely mistake once the
template's comment is read as advisory. Defaulting to the empty set instead of
erroring was the other option considered and rejected: silence would make the
wild-first prioritisation a no-op without saying so, which is the failure this
record is about. An error names the config and the key.

A real cost is accepted: any caller of `beast subsample --config` with a config
that omits the key now exits 2 where it previously ran. Every shipped and
fixture config declares `wild_groups`, so nothing in the repository changes
behaviour, but an analysis config in a pathogen repo that omits it will stop
until the key is added. That is the intended outcome.

### Pitfall

The validator's warning cannot fire on `_template.yaml` itself, because
`config validate` skips the template by design. It fires on a copy of it, which
is where it matters, and that path is what the test exercises. Do not read a
clean `config validate` of the template as evidence the check works.

### How to revisit

If a pathogen genuinely has no wild host groups, `wild_groups: []` is the
correct and now meaningful way to say so, and no revisit is needed. Re-open
this record only if a default set can be derived from the host table itself
rather than hardcoded, which would remove the key's required status.

## DR-016 — Config keys that nothing reads are removed, and an unknown top-level key warns

Dated 2026-12-15. Closes the removal part of #14.

### Decision

`substitution_model`, `subsample.strata`, `temporal_signal.on_weak`,
`temporal_signal.max_concentration`, `segments.concatenate` and
`beast.date_randomisation.chain_length` are deleted from `_template.yaml`, from
the shipped configs and from the test fixture configs. They were never
implemented. `config validate` now warns on a top-level key outside
`KNOWN_TOP_LEVEL` (config.py), so the next dead key is caught when it is added.

### What changed for shipped configs

`substitution_model: HKY+G4` was the value every shipped config already got, so
no shipped result changes. A config in a pathogen repo that named a different
model (GTR, say) got HKY+G4 and no warning before this record. Re-examine any
such result: the run did not use the model the config named.

Replicates run at `beast.chain_length` (beast.py `_randomised_xml`). The gate
message that told the user to lengthen `date_randomisation.chain_length` now says
so.

### Not done

- `temporal_signal.max_concentration`: the key is gone, but 0.75 is still
  hardcoded (temporal.py:236, :261). Making it a config key again is a separate
  decision.
  Settled 2026-12-30 (home#586): no key. The 0.75 is one named constant,
  `_CONCENTRATION_WEAK_ABOVE` in `temporal.py`, stated in SPEC-pipeline.
- Nested unknown keys (for example `beast.foo`) are not warned about; only
  top-level ones. A nested check needs a per-section key list.
  Settled 2026-12-30 (home#586): filed as wildphylo#61, not built.
- `segments.concatenate: always` was read by `validate()` (config.py). Batya
  decided on 2026-12-16 (home#372) to drop that check, and it is gone along with
  its test. The congruence gate alone decides whether segments may be joined.
  Side effect: `virus.reassortment_expected` is now read by no code (btv.yaml
  sets it), so it is a dead key for its own ticket.
  Settled 2026-12-30 (home#586): the key is removed from `btv.yaml` and the
  test fixture; a config that still sets it is ignored without a message.

### How to revisit

Implement a key by adding its read, its validation and a test, then document it
in `_template.yaml` and `SPEC-config.md` in the same change.

## DR-017 — `rule all` requests the build comparison for an unblocked single-locus config

Update 2026-12-30 (home#536, home#549): the comparison is requested for an
unblocked multi-locus config too. `gates compare` compares every locus in one
run, and a regression in any one locus makes the build a regression; the
per-locus verdicts stay in `build_comparison.json` under `loci`.

Decided by Batya on 2026-12-29 (home#535, wildphylo#12 fault 2): option 1, the
comparison is part of the default run, so "every rebuild is compared to the
previous one" no longer depends on someone naming `snakemake publish`.

### Why only when no locus is blocked

`rule publish` takes the Auspice dataset of every locus as input. Requesting the
comparison while a locus is blocked by `temporal_signal.on_fail: stop` would pull
that locus's dataset into the build, which is the thing `final_targets` withholds.
So the comparison is requested when no locus is blocked: all loci pass, or
`on_fail: warn` lets every locus through. With a blocked locus the comparison is
not requested, and the warning that already names the blocked loci says so.
The decision is `wildphylo.targets.select_targets`, tested in `tests/test_targets.py`.

### Cost of the alternative

A comparison over only the passing loci would need a per-locus or partial
comparison rule and a `gates compare` that tolerates missing datasets. That is
larger, and the comparison of a partial build is the less useful one. A manual
comparison (option 2) is what wildphylo#12 found had not happened.

### Multi-locus configs are not covered yet

`gates compare` exits 2 for a config with several loci unless given `--locus`
(`_current_dataset`, gates.py), and the `publish` rule does not pass one.
Requesting the comparison from `rule all` there would fail the end of every
full run, so `select_targets` requests it for single-locus configs only and
logs a note otherwise. The invariant is therefore not enforced for `btv` until
`gates compare` compares every locus (a per-locus TMRCA comparison).

### How to revisit

A failing comparison (verdict `regression`) makes the run exit non-zero. If that
proves too noisy, run the gate with `--exit-zero` in the `publish` rule (option 3
in home#535); the record is still written. Requesting the comparison for a
partial build is a change to `select_targets` and to `rule publish`'s input.

## DR-018 — A locus that loses its dataset between builds is a regression

Decided by Batya on 2026-12-30 (home#559, with home#549): option 1, regression.
When a locus had an Auspice dataset in the previous build and has none in the
current build, `gates compare` gives that locus the verdict `regression`, so the
build's verdict is `regression`, the comparison exits 1 and `publish dataset`
refuses. A locus that is new in the current build, or has no dataset in either
build, stays a note.

### Why

A locus leaving a build takes every sequence of that locus with it, which is the
case the standing rule exists for: a lost sequence or a moved TMRCA is a
regression until explained. By home#549 any regressed locus fails the build.
Whether a build has a dataset is decided by the file existing, not by its
parsing, so a corrupt previous file cannot hide a lost locus.

### Cost of the alternative

A review verdict or a note exits 0, so nothing stops a release unless someone
reads the report; a whole locus could leave a build and the verdict stay `ok`.

### Pitfalls

A locus taken out of the config's analysed loci is also a regression (decided and
added to this record on 2026-12-30, home#565): the comparison looks for datasets of
the previous build that no current locus owns, and each is a regression, whether
the current build has several loci or one. A file in the previous build's
`auspice/` counts as a locus's dataset only when it is named
`<build_name>_<locus>.json`, `<locus>` is no current locus, the name does not end
in `.bak.json` (the backups `auspice entropy` writes) and `<locus>` is not an
Auspice sidecar (`root-sequence`, `tip-frequencies` or `measurements`, bare or
after a locus name and an underscore). The previous config is
not kept, so the file name is all there is to go on. A locus that is still
analysed and whose dataset failed to build is a regression too, and needs the same
explaining or `--exit-zero` as any other.

The scan runs whenever `--build-dir` and `--config` are given, with or without
`--locus`, `--current` and `--previous`: a locus is owned when it is in the config's
analysed loci, whether or not `--locus` selected it. In those modes (one dataset
compared) the report keeps its single-locus shape, so the removed locus is named
in the finding's message and the finding has no `locus` key. Without `--build-dir` the
config is not read, the build name and the loci are unknown, and the scan does not run.

What the rule cannot see:

- A file of another build whose name begins with this build's name and an
  underscore (for example `<build_name>_eu_seg2.json`) is read as a removed locus.
- A locus whose name ends in a sidecar's name is skipped, and `config.py` puts no
  rule on locus names.
- A previous single-locus build beside a current multi-locus one, or a changed
  `build_name`, hides every old dataset, and nothing is reported.
- When the current build has one locus, its own previous dataset is compared only
  if it is the only dataset in the previous build (the old single-dataset rule,
  because the current file has no locus in its name). With several datasets before,
  the surviving locus is not compared and the report does not say so.

### How to revisit

The rule is the branch in `_compare_locus_dataset` (`stages/gates.py`); lowering
it to a warning is a change of its level there. Which files count as a removed
locus's dataset is decided by `_removed_datasets` and `_dataset_locus`, and the
backup name by `BACKUP_SUFFIX` in `stages/auspice.py`. The rule is tested in
`tests/test_compare_builds.py`.

## DR-019 — A combined SH-aLRT/UFboot label supports a node with its UFboot value

When IQ-TREE is given both `tree.alrt` and `tree.ufboot` it writes one label per
internal node, "<SH-aLRT>/<UFboot>". Bio.Phylo keeps that string in
`clade.name` and leaves `clade.confidence` empty, so `segments.splits` and
`stages.tree.clade_support` read no support from it. `collapse_support` never
fired, the congruence report still said weak splits were ignored, and the
`tree clades` support columns were empty.

### What is decided

For a combined label the UFboot value (the second number) is the node's support.
It is the value `collapse_support` compares and the value `clade_support`
reports for a clade's stem and its internal minimum. A plain numeric label is
read as before. A label that is neither a number nor "number/number" (a real
clade name) gives no support and does not raise. One private helper,
`segments._node_support`, does the read for both callers. The "splits with
support below X were ignored" note is written only when at least one split was
collapsed.

### Why UFboot

When both measures are on, the combined support label has two numbers and one
threshold has to pick one. UFboot is the one chosen: it is the measure the
pipeline's `tree.ufboot` setting asks IQ-TREE for, and `segments.collapse_support`
and the `tree clades` `--min-support` are one threshold each, not one per measure.

### What was not done, and what is unchanged

- SH-aLRT is not thresholded. Requiring both measures to pass would need a second
  threshold, a config key and a CLI option, which is a separate decision.
- The threshold is still a single number compared with whatever the single
  support value is. With `tree.alrt` set and `tree.ufboot` 0, IQ-TREE writes one
  number, which is SH-aLRT, and it is compared with the same threshold as before
  this change. Nothing here makes the threshold scale-aware.
- A label that cannot be read as support (three values, a clade name) still
  collapses nothing. `assess_congruence` now adds a note naming the tree when
  `collapse_support` is set and a tree has such a label. It changes no verdict,
  RF value or exit code. A tree with no internal labels gets no note.
- When every split of both trees is collapsed, `normalised_rf` returns 0.0 and
  the verdict was `congruent` (until DR-024). That was true for plain UFboot
  labels too and was left as it was, for the owner to decide. (Settled in DR-024: the pair is
  not compared and reads `unknown`.)

### Effect on results

Results change for trees with combined labels: splits below the threshold are
now collapsed, so a congruence verdict or `max_rf` can differ from earlier runs
on the same trees, and `tree clades` now reports support. Results for trees
with single-number labels are unchanged.

### How to revisit

Thresholding SH-aLRT as well is a change to `_node_support` plus a second
threshold in config. Rerun the congruence step on existing builds that used both
measures to see whether a verdict moves.

## DR-020 — An interval config that would fix a tip's date is refused

**Status:** accepted
**Applies to:** `dates.imprecise_date_policy: interval`, `wildphylo beast xml`
**Decided by:** `_tip_uncertainty_problem` in `wildphylo/stages/beast.py`, tested in `tests/test_beast_xml.py`

### Decision

With `imprecise_date_policy: interval`, `beast xml` exits 1 with a named message
when the metadata gives no tip any date uncertainty, or leaves a tip that needs
sampling without it (the mixed build, below). It used to print a NOTE,
write fixed midpoint tip dates and exit 0. The refusal happens before any output
is written, so a refused run leaves no traits file or XML. The cases:

- no `--metadata`, or the file does not exist;
- the file is empty, has no `accession` column, or has no `date_uncertainty_years` column;
- a tip is missing from the file;
- no `date_precision` column, so day-precision tips cannot be told from imprecise ones;
- a tip that is not day-precision has blank or zero uncertainty (see the mixed
  build below).

A build whose tips are all day-precision still passes: zero is the true
uncertainty there and there is nothing to sample. Non-interval policies are unchanged.

### Why

A fixed midpoint under an interval config reports an HPD narrower than the data
support, and nothing in the output says so (DR-001: the point of choosing
`interval` is that the dates are not known to the day). A NOTE in a log nobody
reads after a multi-day chain is not a gate. Each message names the real fix
first (pass `--metadata`, re-run curate) and offers `midpoint` last, as the
fallback for someone who does accept fixed dates.

### Consequence for hand runs

`beast xml --aln X` with no `--metadata` under the interval policy now exits 1.
The Snakemake workflow already passes the subsample's metadata.

### Alternatives considered

- Keep the NOTE and exit 0: the status quo, which produces the silent narrow HPD.
- Fall back to `midpoint` automatically with a warning: it changes the declared
  policy without the user choosing it, so the run no longer matches its config.
- A bypass flag: `CLAUDE.md` bars bypass flags without a decision record, and the
  config already has the escape (`midpoint`).

### The mixed build is refused too

Decided 2026-12-30, owner's ruling, home#575: "Stop, in this PR: `beast xml`
exits 1 and names the tips." A build where some tips have uncertainty is also
refused when any tip would still get a fixed date although it is not
day-precise. The message gives each group separately, naming up to 10 tips per
group and the count of the rest:

- a tip in the alignment that is missing from the metadata;
- a tip with a blank `date_uncertainty_years` that is not day-precision;
- a tip with zero uncertainty (at or below the threshold `uncertainty_map` uses,
  0.01 years) that is not day-precision.

Day-precision tips with zero or blank uncertainty are not a problem and pass,
mixed with imprecise tips that have uncertainty. That is the normal build.

### Not done

No bypass for a build that has a few such tips on purpose. The way through is to
fix the rows, or to set `imprecise_date_policy` to `midpoint`.

### How to revisit

The condition is `_tip_uncertainty_problem`; it runs for every interval config,
whether or not some tips have uncertainty.

## DR-021 — The Auspice description ends with an acknowledgement, set by `nextstrain.acknowledgement`

**Status:** accepted
**Applies to:** `nextstrain.acknowledgement`, `wildphylo auspice dataset`
**Decided by:** owner's ruling, home#576, 2026-12-30; `_DEFAULT_ACKNOWLEDGEMENT` in `wildphylo/stages/auspice.py`, tested in `tests/test_auspice.py`

### Decision

Decided 2026-12-30, owner's ruling, home#576. Every Auspice dataset description
ends with an acknowledgement, after the description text and the gate verdicts,
separated from them by a blank line. The optional config key
`nextstrain.acknowledgement` (a string) sets it. When the key is left out, or is
empty or only whitespace, the description ends with the pipeline default: the
text under "Acknowledgement of originating and submitting laboratories" in
`README.md`, held once in the package as `_DEFAULT_ACKNOWLEDGEMENT`. A test
checks that the README still contains that text, so the two cannot drift apart
silently. A value that is not a string is a config error. A set value is used
with its leading and trailing whitespace removed.

The default is the first two paragraphs under that heading: the acknowledgement,
and the request to cite the publications and contact the submitting
laboratories. It is not the third, which is about the README's own model (the
Hodcroft lab's and Nextstrain's practice) and would read wrongly inside a dataset
description. Two paragraphs is accepted as the reading of the ruling's
"paragraph" (2026-12-30).

### Why

Sources differ by pathogen. The README's data table says GenBank records carry no
data use terms and Pathoplexus restricted-use records do, so one fixed text
cannot state a build's terms. A pathogen config can name its own sources and
terms in the key, and a build with no such text still carries the general
acknowledgement, so no build goes out without one.

### Not done

- A file in the pathogen repo, read by the pipeline. It adds a path to resolve,
  a missing-file case and a second place to keep in step, for a few sentences
  that fit in the config.
- A constant with no per-pathogen text. It cannot state the terms of a
  restricted-use source, which the README says must be stated.

### How to revisit

If a pathogen's text grows past a few paragraphs, a file option can be added
then. No shipped config sets the key.


---

## DR-022 — `imprecise_date_policy: exclude` is refused until something implements it

**Status:** accepted
**Applies to:** `dates.imprecise_date_policy`, `loci[].imprecise_date_policy`, `wildphylo config validate`
**Decided by:** owner's ruling, home#582, 2026-12-30; `_date_policy_error` in `wildphylo/config.py`, tested in `tests/test_clear_failures.py`

### Decision

Decided 2026-12-30, owner's ruling, home#582. `config validate` reports
`imprecise_date_policy: exclude` as an error, in the top-level `dates` section
and in a `loci` entry. The message says nothing implements it yet and names the
two values that work, `midpoint` and `interval`. Any other unknown value is
still an error that lists those two.

### Why

The validator accepted `exclude`, but no step drops a tip for an imprecise date,
so a config that set it ran as `midpoint` with no message. A choice the owner
made on purpose was not the one the build used. No shipped config sets it, so no
shipped build changes.

### Not done

- Implementing exclusion. It is a modelling choice with its own cost (the
  imprecise tips are often the oldest ones, so dropping them can remove the
  temporal span; see the `exclude` note in `datepolicy.py`) and nobody has asked
  for it for a pathogen.
- Keeping the value and warning. A warning is easy to miss in a long dry-run
  log, and the run would still use the wrong policy.

### How to revisit

When a pathogen needs exclusion, implement it where `interval` is acted on
(`beastxml.py`, `stages/beast.py`), with a test that a tip is dropped, then
allow the value in `_date_policy_error`, in the template comment and in
`SPEC-config.md`. The date-policy recommendation in `datepolicy.py` only ever
returns `midpoint` or `interval`, so it needs no change.


---

## DR-023 — Length defaults match the template: 300 for `fetch.min_length` and `locus.min_usable_length`

**Status:** accepted
**Applies to:** `fetch.min_length`, `locus.min_usable_length` (and the same key per `loci` entry), `wildphylo fetch`, `wildphylo curate`
**Decided by:** owner's ruling, home#582, 2026-12-30; `_DEFAULT_MIN_LENGTH` in `wildphylo/stages/fetch.py` and `_DEFAULT_MIN_USABLE_LENGTH` in `wildphylo/stages/curate.py`, tested in `tests/test_clear_failures.py`

### Decision

Decided 2026-12-30, owner's ruling, home#582. A config that leaves out
`fetch.min_length` gets 300 (it got 200). A config that leaves out
`min_usable_length` gets 300 on every extraction path (the annotation path got 0,
so the `_too_short` tag could never fire there). Each default is one private
constant, so the template and the code state the same number.

### Why

The template already showed 300 for both, so a config derived from it and
trimmed did not get what the template said. A minimum of 0 on one path made the
check a no-op on exactly the path that trusts the feature annotation.

### What changed for configs

Every shipped config sets both keys, so no shipped build moves. A config in a
pathogen repo that left either key out gets the new default: its fetch query
asks for sequences of 300 nt or more, and an annotated feature under 300 nt is
tagged `_too_short`. Look at those configs again and set the key explicitly if
the old behaviour was intended.

### Not done

- Keeping 200 for `fetch.min_length` and changing the template. 300 is the
  figure the template and the other two extraction paths already use.
- A validation warning for a missing key. The default is now the template's, so
  a missing key does what the template shows.

### How to revisit

For a pathogen with short informative sequences, set the key in its config. The
defaults change again only with a new decision record.

---

## DR-024 — A segment pair with no split left to compare is not compared, and reads `unknown`

**Status:** accepted
**Applies to:** `assess_congruence`, `segments.collapse_support`, `wildphylo gates congruence`
**Decided by:** owner's ruling, home#584 and home#585, 2026-12-30; `assess_congruence` in `wildphylo/segments.py`, tested in `tests/test_no_split_left.py`

### Decision

Decided 2026-12-30, owner's ruling, home#584. `assess_congruence` collapses every
split below `collapse_support` before comparing two segment trees. When neither
tree of a pair keeps a split, nothing can be compared. Before this record the
distance was 0.0, which is under `congruent_max_rf`, so the pair read
`congruent` with the note "concatenation is defensible". Now the pair is
recorded as not compared: it has no entry in `pairwise_rf`, and a note names the
two segments, gives the threshold and says no split was left to compare, so the
pair says nothing about congruence. For two segments the verdict is `unknown`
and concatenation is off. No new verdict. `unknown` is what the check already
returns when fewer than four taxa are shared by every segment.

Decided 2026-12-30, owner's ruling, home#585. `mean_rf` and `max_rf` are `None`
(null in `congruence.json`) whenever no pair of trees was compared, in all three
results that compare nothing: fewer than four shared taxa (`unknown`), a single
segment (`congruent`, concatenate true) and no split left in any pair. They were
0.0 in all three. They are numbers whenever at least one pair was compared. The
verdict, `concatenate`, notes and `pairwise_rf` of the first two are unchanged.
The congruence report shows "not compared" for a `None`. A pair that was not
compared is left out of `pairwise_rf` and named in a note. A pair where
one tree keeps splits and the other keeps none is still compared and gets RF
1.0. `normalised_rf` still returns 0.0 for two trees with no split; only
`assess_congruence` treats that case as not compared. A pair of trees with no
resolved split at all is also not compared when collapsing is off (it was RF 0.0
and `congruent`); the note then says neither tree has a resolved split.
Lowering the threshold cannot help such a pair.

### Why

Robinson-Foulds is a count of split differences divided by the number of
splits. With no split on either side there is nothing to count, and 0.0 was the
answer to 0/0, read as perfect agreement. Short, weakly supported segments are
the usual cause, and they are the segments where agreement is least known, so
the check must not report them as agreeing. `unknown` is the verdict the check
already uses when it cannot compare, and it already switches concatenation off,
so no reader of the verdict needs to learn a new value.

### Reading taken for more than two segments

Decided 2026-12-30, owner's ruling, home#585. The ruling in home#584 was written
for a pair. For more segments the verdict is worked out
from the pairs that were compared. If no pair was compared, or if the compared
pairs alone would give `congruent`, the verdict is `unknown`, because an
untested pair cannot be called congruent. If the compared pairs give `mixed` or
`decoupled`, that verdict stands. A note is written for every pair that was not
compared. At the default thresholds this only ever gives `decoupled`: a tree
with no split against a tree with splits is RF 1.0, so whenever some pairs are
compared and some are not, the verdict is `decoupled`. The `congruent` and
`mixed` branches can only be reached with unusual `--congruent-max-rf` or
`--decoupled-min-rf` values.

### Not done

- A new verdict `unresolved`. It adds a value every reader of the verdict must
  learn, for the same effect as `unknown` (concatenation off).
- Keeping `congruent` with a note. A verdict that permits concatenation would
  still rest on nothing having been compared.
- Refusing (an error or a non-zero exit). A build of short segments is a normal
  input, and the report should still be written.

### Cost

A build of short, weakly supported segments that read `congruent` before now
reads `unknown`. Whatever reads the verdict treats it as it treats `unknown`
already. Any concatenation that rested on such a verdict needs another look.
The owner accepted (home#585): "the JSON of a single-segment or
fewer-than-four-taxa result changes from 0.0 to null, and a script outside the
repo that compares `max_rf` to a number fails on those." This also settles the last bullet of DR-019, which left the case to the owner.

### How to revisit

Lowering `segments.collapse_support` (or setting it negative to turn collapsing
off) helps a pair whose splits were collapsed. It cannot help a tree with no
resolved split at all; that needs better data, such as longer segments. To
change the verdict, the place is the `max_rf is None` branch and the
`not_compared` branch in `assess_congruence`. Rerun `gates congruence` on past
builds of short segments to see which ones move.
