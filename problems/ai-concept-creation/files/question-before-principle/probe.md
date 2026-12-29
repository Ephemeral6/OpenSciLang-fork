# Auxiliary tests before held-out scoring

The following are exploratory checks added after seeing P1's teaching note,
before scoring the held-out windows. They cannot identify a unique mechanism.
The teaching note contrasts a moving front with time spent low and the room
for recovery. A model can produce similar forecasts by very different means.

Keep the final observation and all observations of the first three columns
fixed. Change only the fourth and fifth columns of the six rows immediately
before the final row. Test two changes separately.

- Reverse these six rows. This leaves their minima and the current readings
  unchanged, so the donor's seven-row launch statistic is unchanged.
- At the fourth of the six positions, put the last seven rows' minimum of
  each of these two channels minus 5 m/s. This changes the launch statistic
  unless it saturates, without changing the observed endpoint.

Check predictions, conditional on the original actual histories. Count a
response when the absolute change exceeds 1e-7. On cases where the second
intervention moves the revised donor forecast by at least 0.1 times the
training standard deviation of the outcome, compare the signs of movement.
Report the number of qualifying windows. These are artificial probes of
the functions only. They are neither plausible new atmospheric observations
in general nor tests of physical causation. No predictions under these
changes enter the original accuracy or teaching criterion.
