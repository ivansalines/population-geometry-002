# Population Geometry v118 — Fold–Boundary Asymptotic Laws, Dual Normal Crest Balance & Dominance Handover Audit

VM measurements · PCHIP shape4

## Critical laws by active model-event

opening · {'fit': 76}. Median last-six slope = 0.4999999013067776.

closing · {'fit': 116}. Median last-six slope = 1.0000014378199777.

## Signed arc crests at finest resolution, midpoint frame

|Bridge|Model|Early|Late|Balance|Two interior peaks|
|---|---|---:|---:|---:|---:|
|14977 → 16513|reference|-0.023574274|0.0096838398|-0.41765551|1|
|14977 → 16513|half_slope|-0.023574245|0.0096839475|-0.4176504|1|
|14977 → 16513|back|-0.023565397|0.0096631512|-0.41838258|1|
|14979 → 16515|reference|-0.025508961|0.025566207|0.0011208134|1|
|14979 → 16515|half_slope|-0.025508925|0.025566472|0.0011267055|1|
|14979 → 16515|back|-0.025497097|0.025485896|-0.0002196966|1|
|16001 → 17537|reference|-0.025133032|0.018622853|-0.14878408|1|
|16001 → 17537|half_slope|-0.025132998|0.018623051|-0.14877821|1|
|16001 → 17537|back|-0.02512451|0.018593516|-0.14938904|1|

## Local profile comparison

|Source|Model|Half-width|Same sign|Direct RMS|Mirror RMS|Flat RMS|
|---|---|---:|---|---:|---:|---:|
|14977|reference|0.05|0|0.01893595|0.01846772|0.01500075|
|14977|reference|0.1|0|0.1028024|0.09587389|0.06060295|
|14977|half_slope|0.05|0|0.01893608|0.01846778|0.01500078|
|14977|half_slope|0.1|0|0.1028028|0.09587406|0.06060308|
|14977|back|0.05|0|0.01890185|0.01845018|0.01499747|
|14977|back|0.1|0|0.1027377|0.09584865|0.06059127|
|14979|reference|0.05|0|0.004884326|0.004528092|0.01751625|
|14979|reference|0.1|0|0.02874353|0.02362666|0.07030765|
|14979|half_slope|0.05|0|0.004884408|0.004528025|0.0175163|
|14979|half_slope|0.1|0|0.02874383|0.02362644|0.07030789|
|14979|back|0.05|0|0.004959203|0.004579579|0.01750797|
|14979|back|0.1|0|0.02900223|0.02382616|0.07027589|
|16001|reference|0.05|0|0.004029158|0.003067683|0.01786627|
|16001|reference|0.1|0|0.02644547|0.01723714|0.07182939|
|16001|half_slope|0.05|0|0.004029278|0.003067825|0.0178663|
|16001|half_slope|0.1|0|0.02644574|0.0172374|0.07182952|
|16001|back|0.05|0|0.004022851|0.003043748|0.01786868|
|16001|back|0.1|0|0.02643518|0.0171738|0.07184057|

## Additional coefficient interpolation experiment

|N|Frame|Left|Right|
|---|---|---:|---:|
|512|mid|0.79205322265625|0.7921142578125|
|512|CF|None|None|
|512|EF|0.57275390625|0.57281494140625|
|1024|mid|0.8480224609375|0.84808349609375|
|1024|CF|None|None|
|1024|EF|0.58062744140625|0.5806884765625|
|2048|mid|0.8353271484375|0.83538818359375|
|2048|CF|None|None|
|2048|EF|0.5831298828125|0.58319091796875|

The mix coordinate interpolates archived reference and back coefficients. A sign bracket is conditional on sampled peak identity and may include a change of local maximum. Compare resolutions and frames. Profile similarity is descriptive. Read README for normalization and numerical safeguards.
