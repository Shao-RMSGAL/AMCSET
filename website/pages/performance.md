<!-- GPUs and statistics. Numbers from docs/GPU.md ("Which to choose");
     figures drawn for docs/GPU.md and docs/STATISTICS.md. -->

## GPUs

{{include docs/GPU.md#summary}}

![Bar charts of wall time for seven cases on CPU, OpenCL and HIP; the GPU is faster for large runs of light work and slower for several small or heavy-ion cases](/docs/gpu/figures/speed.svg "Wall time per case on a Ryzen 7 7800X3D and an RX 7900 XTX. The GPU was shared with other work, so these are indications, not a benchmark. Some cases are slower on the GPU.")

[GPU documentation](/docs/GPU.md)

## How precise is a result?

AMCSET can report the standard error of every result and stop a run as soon as the quantities you watch are precise enough. TRIM reports no errors. All of this is optional.

```
amcset run fe.json -n 1000000 --converge 1%
amcset run fe.json --converge 1% --variance-reduction auto
```

![Two log-log plots of relative standard error falling with the number of ions, close to one over the square root of N](/docs/statistics/figures/convergence.svg "Errors fall as one over the square root of the number of ions.")

Optional variance reduction (antithetic pairs, stratified first draws, splitting) helps particular cases, such as slow heavy ions or transmission; none is on by default. [Statistics documentation](/docs/STATISTICS.md)
