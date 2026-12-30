# Can an imperfect photonic crystal cavity still detect kerosene in petrol?

A simulation study. No device was built or measured.

## Why this question

Kerosene mixed into petrol changes its refractive index very slightly. A thin fuel-filled gap
between two mirrors lets light through at one sharp wavelength, and that wavelength moves when
the index changes. Real layers are never made to the exact thickness, so I ask: does the reading
survive those errors, and does calibrating each device help?

## Method

* Structure: glass | (SiO2/TiO2) x 6 | fuel gap | (TiO2/SiO2) x 6 | glass, normal incidence.
* Indices (assumed, lossless, no dispersion): TiO2 2.40, SiO2 1.46, glass 1.52.
* Design wavelength 589 nm; gap optical thickness two wavelengths (about 834 nm thick).
* Fuel indices: measured values at 589 nm from reference 1, interpolated linearly.
* Transfer matrix method; the code is checked against the quarter-wave mirror formula.
* 400 random devices per error case, fixed random seed, 0.02 nm read-out noise.

## Results

Perfect device: the peak moves from 589.00 to 595.50 nm between pure petrol and pure kerosene
(about 302 nm per refractive index unit). Linewidth 0.33 nm, Q about 1800.

RMS error in estimated kerosene content (percentage points):

|Mirror layer error|Gap error|Ideal curve|Calibrated per device|
|-|-|-|-|
|0%|0 nm|0.3|0.34|
|1%|0 nm|8.0|0.34|
|2%|0 nm|15.1|0.34|
|5%|0 nm|31.6|0.34|
|0%|2 nm|14.3|0.34|
|0%|10 nm|42.9|0.34|
|2%|10 nm|43.5|0.34|

The layer and gap errors in the first two columns are standard deviations. Large "ideal curve" errors are limited by the 0-100% range of
the curve, so they understate how far off the peak is.

![Spectra](1_spectra.png)
![Calibration](2_calibration.png)
![Errors](3_errors.png)

**Main finding:** once the layers are imperfect, the design curve gives wrong readings. Testing
each device with pure petrol and pure kerosene first removes almost all of that error.

## What limits the result

|Test (perfect device)|Effect|
|-|-|
|Read-out noise 0.02 / 0.1 / 0.5 nm|0.3 / 1.6 / 7.5 points RMS|
|Straight-line instead of measured index curve|up to 7.2 points|
|1 C warming (assumed dn/dT = -4e-4 per C)|about 1.9 points|

## Limitations

* The calibrated case uses the same index curve to generate and to read the data, so it is
optimistic. It does not test a different batch of petrol or kerosene.
* Real petrol composition varies, so index alone cannot identify what was added.
* The index data come from one source. Temperature dependence is assumed, not measured.
* Absorption, material dispersion, tilted light, surface roughness, non-parallel gaps and gap
changes after calibration are ignored.

## Run it

```bash
pip install -r requirements.txt
python sensor.py   # takes about two minutes and remakes the figures and results
```



## Prior work and sources

Photonic sensing of fuel adulteration is an established topic; this project makes no claim of
being first.

1. Tomar and Tomar, Journal of Pure and Applied Ultrasonics 33, 3-7 (2011). Index data.
http://www.ultrasonicsindia.org/211PART12.pdf
2. Preprint, "A Highly Sensitive Surface Plasmon Resonance Sensor for Reliable Fuel
Adulteration Monitoring", Research Square.
https://assets-eu.researchsquare.com/files/rs-9695894/v1_covered_6c9f5db5-474f-4533-aa6b-23c9200a2695.pdf
3. H. A. Macleod, Thin-Film Optical Filters. Background on the transfer matrix method.

