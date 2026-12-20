# Engineering pilot

`python -m experiments.pilot` sampled 256 evolving worlds per environment, starting with 16 coin followers. Columns at each checkpoint are means over all worlds including inactive zeros. These snapshots motivated the switch-rate grid, a larger set of independent simulations and a focus on policy direction. They are not pooled into later analyses.

At t = 359 with capacity 128 the four environmental reversal probabilities 0.01, 0.12, 0.35 and 0.8 gave active fractions 0.313, 0.344, 0.438 and 0.488. The signed reliance means were 0.291, 0.148, 0.020 and −0.086. These endpoint compositions mix differential survival with within-world change. A high fraction active can coexist with little use of the record. The clock is per **visit**, so multiple contexts do not by themselves imply more frequent expiry. A per-step clock is a planned challenge.
