# mrssm: Multi-Response Sequential Sampling Models

Density and random generation functions for multi-response sequential
sampling models. In a multi-response task several of the alternatives
are selected in order, and each selection has a response time. The
models are races between accumulators, one per alternative: the
multi-response racing diffusion model
([MRRDM](https://kiante-fernandez.github.io/mrssm/reference/MRRDM.md))
and the multi-response linear ballistic accumulator
([MRLBA](https://kiante-fernandez.github.io/mrssm/reference/MRLBA.md)).
Other models can be built on them, with a drift rate rule of your own
(`drift_fun` of
[`dMRRDM()`](https://kiante-fernandez.github.io/mrssm/reference/MRRDM.md))
or an accumulator of your own
([`dMRrace()`](https://kiante-fernandez.github.io/mrssm/reference/dMRrace.md)).
The likelihood is derived in the section "The likelihood" of
[MRRDM](https://kiante-fernandez.github.io/mrssm/reference/MRRDM.md).

## References

Fernandez, K. A., Callaway, F., Karmarkar, U. R., & Krajbich, I. A
multi-response sequential sampling model of the order and timing of
selections. Manuscript.

## See also

Useful links:

- <https://kiante-fernandez.github.io/mrssm/>

- <https://github.com/kiante-fernandez/mrssm>

- Report bugs at <https://github.com/kiante-fernandez/mrssm/issues>

## Author

**Maintainer**: Kiante Fernandez <kiantefernan@gmail.com>
([ORCID](https://orcid.org/0000-0002-8493-880X))
