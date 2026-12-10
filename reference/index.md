# Package index

## Multi-response race models

Density (`d`) and random generation (`r`) functions for the
multi-response racing diffusion model and the multi-response linear
ballistic accumulator. Their arguments are those of the `rtdists`
functions for the same model, plus the number of selections `k`.

- [`dMRRDM()`](https://kiante-fernandez.github.io/mrssm/reference/MRRDM.md)
  [`rMRRDM()`](https://kiante-fernandez.github.io/mrssm/reference/MRRDM.md)
  : The Multi-Response Racing Diffusion Model (MR-RDM)
- [`dMRLBA()`](https://kiante-fernandez.github.io/mrssm/reference/MRLBA.md)
  [`rMRLBA()`](https://kiante-fernandez.github.io/mrssm/reference/MRLBA.md)
  : The Multi-Response Linear Ballistic Accumulator (MR-LBA)

## Models of your own

The density of a multi-response race for an accumulator of your own,
given the density and the distribution function of its finishing time. A
drift rate rule of your own is the `drift_fun` argument of
[`dMRRDM()`](https://kiante-fernandez.github.io/mrssm/reference/MRRDM.md).

- [`dMRrace()`](https://kiante-fernandez.github.io/mrssm/reference/dMRrace.md)
  : A Multi-Response Race Between Accumulators of Your Own
