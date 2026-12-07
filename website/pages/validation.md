<!-- Validation. Every number comes from docs/VALIDATION.md ("In brief" under
     §1) and the review's figures (docs/validation/); the notices from
     README.md. -->

The numbers below are summarised from the [validation document](/docs/VALIDATION.md), which gives the cases, parameters and scripts. A [longer review with figures](/docs/validation) is also available.

{{include docs/validation/README.md#overview-figure}}

## Against SRIM-2013 TRIM

{{include docs/VALIDATION.md#trim-summary}}

{{include docs/validation/01-trim.md#trim-z-figure}}

<div class="amc-note" markdown="1">
{{include docs/VALIDATION.md#trim-runs}}
</div>

## Against measurements

{{include docs/VALIDATION.md#measurements}}

{{include docs/validation/04-ranges.md#ranges-figure}}

## Electrons, positrons and photons

{{include docs/VALIDATION.md#electrons}}

![Two scatter plots: measured electron backscatter coefficients and ranges against AMCSET's, close to the diagonal](/docs/electron/validation_summary.svg "Electron backscatter and ranges against measurements.")

## Limitations

<div class="amc-note" markdown="1">
{{include README.md#electron-note}}

{{include README.md#crystal-note}}
</div>

See the [known issues](/docs/KNOWN_ISSUES.md) and the [roadmap](/docs/ROADMAP.md).
