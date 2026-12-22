# Validation of `pidtune()`

These checks take too long for the tests, or need a file that isn't in this repository.

## Comparing it with published optimal designs

`published_optima.py` checks `rtcbook.pidtune()` without a crossover against the 1,072 optimal PI and PID designs in a report by Olof Garpinger. [The method note](../docs/pid-tuning.md#how-it-compares-with-published-optima) shows the result.

The report may not be redistributed, so it isn't in this repository.

1. Download the report (PDF): <https://lup.lub.lu.se/search/files/3206187/7792239.pdf>

   Garpinger, O. (2015). *Optimal PI and PID Parameters for a Batch of Benchmark Process Models Representative for the Process Industry*. Report TFRT-7645, Lund University.

2. Install `pdftotext`, which is part of Poppler (`brew install poppler` on macOS, `sudo apt install poppler-utils` on Ubuntu).

3. In `python/rtcbook`, run

   ```
   uv run python validation/published_optima.py path/to/7792239.pdf
   ```

Options:

- `--every 10` tries only every tenth process.
- `--pidf` also designs PIDFs with three filter ratios, and compares them with the PIs and PIDs.
- `--jobs 4` sets the number of processes that run at the same time.
- `--save results.json` writes every design to a file. It contains numbers from the report, so don't publish it.

With `--pidf`, allow up to 45 minutes with 6 jobs on an M-series Mac.

## Comparing the search with a separate one

`random_plants.py` compares the search with a limit on the noise with a separate one, on random plants with random limits. The separate search starts from random points and varies all the gains freely. The method note shows the results [for `Mn`](../docs/pid-tuning.md#comparison-with-a-separate-search-1) and [for `noise` and `H2`](../docs/pid-tuning.md#comparison-with-a-separate-search-2).

In `python/rtcbook`, run

```
uv run python validation/random_plants.py
```

Options:

- `--limit noise` or `--limit H2` limits the random noise of a program or the H2 norm. The default is `Mn`.
- `--filter measurement` designs PIDFs with the filter on the measurement, for `--limit noise`. `--limit H2` always does.
- `--count 24` tries fewer plants. The default is 240.
- `--first 1000` starts from another random seed. The default is 7000, which gives the plants of the note.
- `--jobs 4` sets the number of processes that run at the same time.
- `--save results.json` writes every result to a file.

## Comparing the search at a given crossover

`given_crossover.py` does the same for `pidtune()` with `wc` and `Ms`: random plants, types, crossovers, limits and margins, some with a program. A third of the limits come from designs with two equal zeros, so they don't depend on the search. [The method note](../docs/pid-tuning.md#comparison-with-a-separate-search) shows the result.

In `python/rtcbook`, run

```
uv run python validation/given_crossover.py --count 480
```

It has the options `--count`, `--first`, `--jobs` and `--save` too. The defaults are 240 problems from the seed 1000.

## Comparing the two filters

`measurement_filter.py` designs a PIDF with each kind of filter at the same random noise, for 12 plants at five sample rates and for the motor of the book's section 8.5. [The method note](../docs/pid-tuning.md#when-it-helps) shows the result.

In `python/rtcbook`, run

```
uv run python validation/measurement_filter.py
```

It has the options `--jobs` and `--save` too.

## Comparing SIMC and AMIGO with the least load error

`rules.py` tunes the 134 processes of Garpinger's batch by SIMC, iSIMC and AMIGO, as PI and PID, through `rtcbook.simc()` and `rtcbook.amigo()`. It judges each design with the process's exact delay, and compares its load error with the least one that a design with the same peaks of S and T can have, and with the least at peaks of 1.4. [Part 5 of the method note](../docs/pid-tuning.md#how-they-compare-with-the-least-load-error) shows the result.

The processes are written out in the script, and no numbers from Garpinger's report are used, so the results can be published.

In `python/rtcbook`, run

```
uv run python validation/rules.py
```

Options:

- `--every 10` tries only every tenth process.
- `--sweep` also varies SIMC's `tau_c` from θ/2 to 3θ on four of the processes and the course's motor, and compares each design with the least load error at its own peaks. For the motor's PIDFs it also holds the random noise (`noise`) and the kind of filter to the design's, because `pidtune`'s PIDF otherwise ties its filter to the crossover. It also computes the least load error at peaks of 1.2 to 2 and above, for a plot of the trade-off.
- `--jobs 4` sets the number of processes that run at the same time.
- `--save results.json` writes every result to a file.

Where a rule's design has peaks above 2, the highest limit `pidtune` takes, the script calls `rtcbook.tuning.optimal.least_error` directly, and the saved result says so. With `--sweep`, allow about 5 minutes with 4 jobs on an M-series Mac.
