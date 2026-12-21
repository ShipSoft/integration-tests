# SHiP integration tests

Runs the SHiP software chain end to end and checks what each stage hands to
the next:

1. `build_geometry` (shipgeometry) writes the full SHiP geometry.
2. aegir simulates a muon gun through it, with the muon-shield and
   spectrometer field maps from ship-field-maps.
3. Shannon digitises the hits.
4. Trout reconstructs them.

Each package's own tests use synthetic input. These tests feed every stage
the real output of the stage before it, so they catch mismatches in file
layout, product names, detector ids and data-model versions between the
repositories. The
[Integration tests](https://shipsoft.github.io/Documentation/dev-guide/ci-and-conventions/#integration-tests)
section of the developer guide explains where they fit into CI.

## Running

```sh
pixi run test        # chain + validate
pixi run chain       # only run the chain, outputs in chain-output/
pixi run validate    # only check chain-output/
```

`scripts/run_chain.sh` reads its settings from the environment (`EVENTS`,
`SEED`, gun parameters and more; see the comment at its top). Each stage's
rendered configuration and log are kept in `chain-output/` next to its
output.

### Against local checkouts

To run your branches of aegir, Shannon or Trout in the chain, build each
checkout in its own environment and point the chain at it. With the
repositories side by side:

```sh
for repo in aegir Shannon Trout; do pixi run --manifest-path ../$repo/pixi.toml install; done
AEGIR_INPUTS=resources SHANNON_POT_ON=source TROUT_READS=windows \
AEGIR_RUN="pixi run --manifest-path $PWD/../aegir/pixi.toml" \
SHANNON_RUN="pixi run --manifest-path $PWD/../Shannon/pixi.toml" \
TROUT_RUN="pixi run --manifest-path $PWD/../Trout/pixi.toml" \
AEGIR_WORKFLOWS=$PWD/../aegir/workflows \
TROUT_WORKFLOWS=$PWD/../Trout/workflows \
pixi run test
```

Leave out any of the `*_RUN` variables to use the released package for
that stage instead, and with it the stage's setting: `AEGIR_INPUTS`,
`SHANNON_POT_ON` or `TROUT_READS`. For aegir 0.5 or older, set
`DETECTOR_IDS=positional`.

## What is checked

`scripts/validate_chain.py` checks, per stage:

- aegir writes one entry per event, only SHiP detector ids (0 to 4), and
  hits in the upstream tagger, straw tubes, calorimeter and timing detector.
- Shannon writes each detector's hits to that detector's collection, no
  more hits than aegir simulated, shifts them by its per-spill time offset
  (`POT`, default 1e7, sets the window to 0 to 300 ns), and passes the
  simulation truth through unchanged.
- Trout writes every reconstruction output and carries Shannon's hits into
  its per-detector collections.
- Trout's spectrometer tracks match the gun muons: at least 90% of the
  muons with hits in all four straw stations have a track, and for at least
  90% of the muons that have one, the assigned track's momentum is within
  10% of the truth. Muons without a track count only against the first
  threshold. Thresholds are constants just above `truth_muons` in the same
  script.

## Known problems

The track checks currently fail and run with `--tracking report`, which
prints them as known failures without failing the job:

- Trout 0.3.1 seeds only hit pairs whose times differ by less than 5 ns,
  but real hits in stations 1 and 2 are at least 6.7 ns apart (time of
  flight over 2 m), so no muon gets a track
  ([Trout#46](https://github.com/ShipSoft/Trout/issues/46)). The tracks it
  does find pair hits of different events whose time offsets happen to
  line up.
- With the times corrected by hand, Trout finds every muon, but it pairs
  every station-1 hit with every station-2 hit and keeps the duplicates
  ([Trout#47](https://github.com/ShipSoft/Trout/issues/47)), and its
  placeholder 100 mm hit uncertainty leaves the momentum unmeasured
  ([Trout#48](https://github.com/ShipSoft/Trout/issues/48)).

Shannon's output has no spill boundaries and Trout up to 0.4 hands the
whole input file to every spill, so the chain reconstructs all events as a
single spill ([Shannon#51](https://github.com/ShipSoft/Shannon/issues/51)).

Change the `validate` task to `--tracking require` once Trout reconstructs
real straw-tube hits.

## CI

`chain.yml` runs `pixi run test` on the released packages locked in
`pixi.lock`, on pull requests, on pushes to main and weekly.

`chain-mains.yml` builds aegir, Shannon and Trout from their main branches,
each in its own pixi environment, and runs the chain across them nightly.
The stages only exchange files, so they need not share an environment. This
job is advisory and requires the track checks, so it stays red until Trout
handles real hits.

aegir up to 0.5 numbers detectors by their position in `sensitive_volumes`;
later versions take the detector from each entry. `DETECTOR_IDS` selects
the form: `explicit` (the default) or `positional` for aegir up to 0.5.

aegir up to 0.6 takes the geometry and the field as sources, later versions
as phlex resources. `AEGIR_INPUTS` selects between them: `sources` (the
default, for the released package) or `resources` (for main).

Shannon up to 0.5 reads `pot` in `digitise_hits`, later versions in
`read_sim_file`. `SHANNON_POT_ON` selects between them: `module` (the
default, for the released package) or `source` (for main).

Trout up to 0.4 reconstructs the whole input as one spill, later versions
cut it into time windows. `TROUT_READS` selects between them: `spill` (the
default, for the released package) or `windows` (for main).

## Contributing

Install the git hooks with `pixi run install-hooks`; `pixi run lint` runs
them on all files. Commits follow
[Conventional Commits](https://www.conventionalcommits.org). See
[AI_POLICY.md](AI_POLICY.md) for the use of AI tools.
