# Weekly tip sampling

How the sampled tree is built since the `weekly-sampling` branch, and what changed around it.

## Why

ReMASTER used to sample the tips itself, with a sampling rate `psi` that was switched on inside
the observed period. In an extreme scenario the epidemic is so large that this produces far more
tips than the BEAST inference can handle in reasonable time, and the tips bunch up where the
epidemic is biggest.

Now the simulation produces only a **full tree**, and the tips of the **sampled tree** are drawn
afterwards: a few per week, at random, from the tips of the full tree. The number of sequences is
then set by `tips_per_week` instead of by the size of the epidemic, and they are spread evenly
over the period.

## The chain

| step | script | what it does |
|---|---|---|
| 1 | `create_remaster_xml.py` | ReMASTER XML. `sampling_rate = [0]`, so only the full tree is logged |
| 2 | `sample_weekly_tips.py` | draws `tips_per_week` tips per week from the full tree and prunes it to them |
| 3 | `compute_sampling_proportion.py` | measures the realized sampling proportion per section from the trajectory |
| 4 | `sequence_mutation.py` | simulates the sequences along the pruned tree |
| 5 | `make_beast_config.py` | writes the Re priors **and** the sampling-proportion skyline into the BEAST config |
| 6 | `make_beast_xml.py` | fills `templates/beast_xmls/template_sp_skyline.xml` |

Settings in `configs/config_snakemake.yml`:

```yaml
start: 0.2                  # the sampling window, in years since the start of the process
end: 0.7
tips_per_week: 5            # tips drawn per interval (all of them if a week has fewer)
sampling_interval_days: 7    # length of one interval
```

## The simulation (step 1)

`configs/config_remaster_xml.toml` no longer samples:

```toml
birth_rate = [76.65]
death_rate = [73]      # the whole removal rate; it used to be split into death + sampling
sampling_rate = [0]
size_population = "removed"
min_tips = 100         # applies to size_population
```

`size_population` says which counter `min_tips` / `max_tips` constrain. It has to be `"removed"`
(every individual ever removed, i.e. the tips of the full tree), because ReMASTER's `sampled`
counter now stays 0. With a sampling rate of 0 the sampled-tree logger is left out of the XML.

Splitting the old `death 71.175 + sampling 1.825` into `death 73` leaves the epidemic dynamics
unchanged: the total removal rate was already 73 per year everywhere.

## Drawing the tips (step 2)

The tips of the full tree are the removal events of the process, so a tip drawn from it is an
individual sampled at the moment it was removed — exactly what BDMM-Prime assumes with
`removalProb = 1`. Pruning keeps the branch lengths, so the drawn tips stay at the times they
were simulated at and the topology of the sampled lineages is the simulated one.

Times are years since the start of the process (t = 0 at the origin), the same axis as the
trajectory and as `start` / `end`. The tree file does not store its root time, so it is recovered
from `--process-length`: the deepest tip of a full tree is the `PunctualReaction` that removes
everyone at the end, hence `root_time = process_length - max(distance from root)`.

Outputs per tree, in `data/sampled_trees/tree_<id>/`:

* `sampled.trees` — the pruned tree
* `sampling_times.csv` — `name,time,week` for every drawn tip
* `weekly_counts.csv` — `week,start,end,n_candidates,n_sampled`, to see which weeks were short

`sequence_mutation.py` takes the times from `sampling_times.csv` (`--sampling-times-csv`) instead
of pairing the tips with the trajectory by order, and `--tree-index 0` because the weekly sampling
writes one tree per file while `--tree-id` still names the simulation.

## The sampling proportion (step 3)

It is no longer a parameter of the simulation, so it is measured per section:

```
sampling proportion = tips drawn in the section / individuals removed in the section
```

The numerator comes from `sampling_times.csv`, the denominator from the trajectory (every
transition in which `I` drops by exactly one; the `PunctualReaction` at the end drops many at
once and is not counted). With a fixed number of tips per week and a growing epidemic the
proportion falls over time, which is the whole point of measuring it.

The output has the same columns as the EpiSewer summaries (`section, variable, start, end, mean,
sd`, plus `n_sampled` and `n_removed` for inspection), so `make_beast_config.py` can read it. The
`sd` is the binomial standard error of the section, floored at `--min-sd`.

## In BEAST (steps 5 and 6)

The sampling proportion is **not known in reality**, so BEAST infers it, with BDMM-Prime's
zero-excluding **uniform** prior on every interval — the same prior as in
`template_uniform_sp_prior.xml`, only over a vector instead of a single value. The measured
values are for evaluating and plotting the results, not for the inference.

`make_beast_config.py --sampling-csv ...` rewrites the `[sampling]` table of the config as a
skyline whose intervals are the sections:

```toml
[sampling]
estimate = true
dimension = 10                        # one estimated proportion per section
initial = 0.1                         # MCMC starting value, not a prior
zero_before_window = true
change_times = [0.05, 0.1, ..., 0.5]  # ages, years back from the end of the last section
```

`--sampling-mode` chooses what BEAST is told:

| mode | what goes into the config |
|---|---|
| `estimated` (default) | only the interval boundaries; every section's proportion is inferred under the uniform prior |
| `fixed` | the measured values as they are, `estimate = false`; nothing about sampling is inferred |

The last, oldest interval is fixed to 0 in every mode: nothing could be sampled before the
window, and without it BEAST would assume the window's sampling proportion all the way back to
the origin, which biases the oldest Re interval (the root of the sampled tree lies well before
the window). While the other intervals are estimated, `feast.function.Concatenate` glues the
estimated vector and that fixed 0 into the one `skylineValues` function BDMM-Prime asks for —
`skylineValues` is an `Input<Function>`, so it does not have to be a single `RealParameter`.
`--no-sampling-zero-before-window` turns it off.

The interval order is the same as for `[re_prior]`: with `--reverse-sections`, index 0 is the
most recent interval and the change times are ages measured back from the end of the last
section.

The scale operator's weight is `3 x number of estimated intervals`, because a `ScaleOperator` on
a vector moves one randomly picked element per proposal; with a single proportion that is the
old weight of 3.

`templates/beast_xmls/template_sp_skyline.xml` is the old
`template_uniform_st_prior_with_less_loggers.xml` with four placeholders for the sampling
proportion (state node, the `<samplingProportion>` element, the prior(s) and the operator). When
the skyline is fixed, the state node, the prior and the operator are dropped and the values sit
inside the element itself. The old template still works: a config without `[sampling] values`
gives one estimated proportion with the zero-excluding uniform prior, exactly as before.

## Evaluating the result

`data/sampled_trees/tree_<id>/sampling_proportion_sections.csv` holds the realized proportion of
every section of that simulation, with the tip and removal counts it came from. It differs per
simulation, so it is a per-tree truth, not a single number: `compare_beast_logs.py`, which pools
the trees, no longer gets a `samplingProportion` truth.
