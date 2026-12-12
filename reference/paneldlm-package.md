# paneldlm: penalized distributed lag models for area-level count panels

A typical analysis:

1.  [`lag_block()`](https://tm-pham.github.io/paneldlm/reference/lag_block.md)
    specifies the exposure lags and basis;
    [`add_lags()`](https://tm-pham.github.io/paneldlm/reference/lag_matrix.md)
    builds lag columns on the full panel when rows will be filtered
    first.

2.  [`fit_dlm()`](https://tm-pham.github.io/paneldlm/reference/fit_dlm.md)
    fits the model with
    [`mgcv::bam()`](https://rdrr.io/pkg/mgcv/man/bam.html), optionally
    with Conley spatial HAC standard errors
    ([`conley_control()`](https://tm-pham.github.io/paneldlm/reference/conley_control.md))
    and group-specific lag-responses (`by`).

3.  [`lag_response()`](https://tm-pham.github.io/paneldlm/reference/lag_response.md),
    [`cumulative_effect()`](https://tm-pham.github.io/paneldlm/reference/lag_response.md)
    and
    [`test_heterogeneity()`](https://tm-pham.github.io/paneldlm/reference/test_heterogeneity.md)
    summarize the lag-response.

4.  [`attributable()`](https://tm-pham.github.io/paneldlm/reference/attributable.md)
    gives attributable cases and fractions.

## Author

**Maintainer**: Thi Mui Pham <mui.k.pham@gmail.com>
