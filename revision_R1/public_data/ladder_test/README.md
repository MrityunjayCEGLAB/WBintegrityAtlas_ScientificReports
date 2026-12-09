# Ladder test set: reading band distances for the WB-IntegrityAtlas Explorer ladder tool

This folder holds 14 real western-blot images. You can use them to try the Explorer's "band mass from the molecular-weight ladder" tool and to check its answers. Each image has a set of size-marker positions and one target protein band, all already measured.

## What is in the folder
| Item | What it is |
|---|---|
| `images/` | The 14 blot images. Files 01–07 are single panels cropped from YCharOS knockout-validation figures. Files 08–14 are full Human Protein Atlas blots. |
| `overlays/` | The same images with the measured positions drawn on: blue lines for markers, a red line for the target band. Open these to check any number by eye. |
| `measurements.csv` | Every measured position, one row per band. Opens in Excel. |
| `SOURCES.md` | Where each image came from, its licence, the lanes, how the target band was identified, and caveats. |

## The idea in one paragraph
On an SDS-PAGE gel, the distance a protein travels is related to the logarithm of its mass. The ladder gives several known masses at known distances. The Explorer interpolates the logarithm of the mass between the two marker bands on either side of your band (point-to-point calibration), and reports a straight line through all markers as a check. **Distance** means how far a band is from the top of the image, in any unit (pixels, millimetres on a printout), as long as the markers and the band use the same unit.

## The quickest way: click on the image in the Explorer
1. Open the Explorer, go to **Check a band (MW query)** and expand **Estimate the band mass from the ladder**.
2. Expand **Measure the positions on a blot image** and choose one of the files in `images/`. The image stays in your browser; nothing is uploaded.
3. In **Marker masses, top to bottom (kDa)**, type the marker masses listed for that image below, for example `72, 42, 24, 15` for image 01.
4. Click the centre of each marker band, or the tick mark beside each kDa label for images 01–07, from top to bottom. Then click the target band; the overlays in `overlays/` show where it is.
5. Press **Estimate mass** and compare the result with the expected values in the last table of this file.

## How to read distances off an image yourself
1. Open the image in any viewer that shows the cursor position in pixels, for example:
   - Windows Paint (bottom-left corner)
   - macOS Preview with the Inspector, or Fiji/ImageJ (status bar)
   - GIMP (bottom-left corner)
2. For each marker, put the cursor on the **middle** of the marker band, or, where there is no visible ladder lane, on the small tick "-" printed next to the kDa number. Write down the **y** value, which is the distance from the top.
3. Do the same for the middle of the protein band you want to size.
4. Use the same image file and the same zoom for every reading. Rows measured on one image cannot be mixed with rows from another image or crop.

The numbers in `measurements.csv` were made this way, but with a computer. It averaged the darkness across the lane and took the centre of each band. Readings by hand will usually agree to within 2–3 pixels.

## How to enter them in the Explorer ladder tool
1. In the ladder box, type one marker per line as **kDa, a space, then the distance**. For image 01 (PARK7):
   ```
   72 104.5
   42 147.5
   24 209.5
   15 253.5
   ```
2. In the band-distance box, type the target band's distance: **213**.
3. Press **Estimate mass**. The tool returns the estimated mass. Compare it with:
   - the **reported** size (column `target_reported_kda`)
   - the **theoretical** size from the protein sequence (column `target_theoretical_kda`)

## Things to keep in mind
- **Use only markers from the same image.** Each image is its own gel.
- **Stay inside the ladder if you can.** For LGALS1 (image 12) the band sits below the smallest marker. For CAD (image 14) it sits above the largest. The tool must extrapolate, so expect larger errors. These two are included on purpose, as stress tests.
- **Real ladders are curved on a semi-logarithmic plot**, especially on gradient gels (4–20%). For this reason the Explorer uses the two markers on either side of the band (point-to-point) and shows a single straight line through all markers only as a check.
- **Theoretical mass is not the same as apparent mass.** Several proteins truly run higher than their sequence mass (HSP90AA1, NR3C1, MSH2). A correct calculation can still differ from the theoretical value by 10–20%.
- **The two kinds of "reported" size differ:**
  - **YCharOS rows (01–07):** the predicted band size printed in the report, which is essentially the theoretical mass.
  - **HPA rows (08–14):** HPA's own ladder-based estimate for that band. It is the better benchmark for a ladder calculator.
- **Faint or omitted markers:**
  - A few HPA ladder bands are faint (noted as FAINT in the csv).
  - One (MSH2, 48 kDa) was left out because it could not be told apart from nearby unlabelled bands.
- **YCharOS ticks are a stand-in for the ladder.** In images 01–07 the ladder itself is not shown, so the printed tick marks beside the kDa numbers stand in for it. Their accuracy depends on how carefully the authors placed the labels.

## Ready-to-paste values for all 14 images
Distances are pixels from the top of the file in `images/`.

**01_PARK7_YCharOS_A0987.png** (PARK7; reported 20 kDa, UniProt 19.9 kDa)
```
72 104.5
42 147.5
24 209.5
15 253.5
```
Target band distance: **213**

**02_CSNK2A1_YCharOS_ab76040.png** (CSNK2A1; reported 45 kDa, UniProt 45.1 kDa)
```
130 80.5
75 116.5
48 155.5
35 186.5
20 238.4
```
Target band distance: **165.3**

**03_STXBP1_YCharOS_ab124920.png** (STXBP1; reported 67.5 kDa, UniProt 67.6 kDa)
```
180 92
100 131.5
63 177
35 252.5
20 320
```
Target band distance: **170.4**

**04_MSN_YCharOS_MA5-32231.png** (MSN; reported 68 kDa, UniProt 67.8 kDa)
```
245 72.5
135 114.5
100 146.5
75 172.5
63 196.5
48 230.5
35 268.5
25 303.5
17 337.5
```
Target band distance: **183.1**

**05_NR3C1_YCharOS_12041.png** (NR3C1; reported 85.7 kDa, UniProt 85.7 kDa)
```
270 75.5
175 96.5
130 116.5
95 139.5
66 160.3
52 188.5
37 229.5
30 258.5
16 305.5
```
Target band distance: **137.4**

**06_KIF5A_YCharOS_92872.png** (KIF5A; reported 117.3 kDa, UniProt 117.4 kDa)
```
245 105
100 154
48 223.5
25 295
```
Target band distance: **139.5**

**07_PLCG2_YCharOS_55512.png** (PLCG2; reported 148 kDa, UniProt 147.9 kDa)
```
245 80.5
135 102.5
75 143.5
48 191.5
25 264.5
```
Target band distance: **99.9**

**08_RHOA_HPA_CAB005052.jpg** (RHOA; reported 23 kDa, UniProt 21.8 kDa)
```
229 20.6
112 65.8
84 104
48 170.4
32 250
27 294.8
17 372.6
```
Target band distance: **317.1**

**09_PKM_HPA_CAB019421.jpg** (PKM; reported 58 kDa, UniProt 57.9 kDa)
```
250 30.6
130 56.3
95 84.2
72 110.6
55 143.2
36 199.9
28 236
17 318.6
11 376
```
Target band distance: **132.6**

**10_HSP90AA1_HPA_CAB002058.jpg** (HSP90AA1; reported 95 kDa, UniProt 84.7 kDa)
```
250 15.4
130 44.5
95 76.1
72 103.5
55 138.9
36 199
28 236.6
17 316.5
11 379.9
```
Target band distance: **79.5**

**11_MSH2_HPA_CAB009572.jpg** (MSH2; reported 113 kDa, UniProt 104.7 kDa)
```
219 24.3
111 69.6
83 101
32 217.9
26 281.3
17 349.4
```
Target band distance: **68.6**

**12_LGALS1_HPA_CAB002157.jpg** (LGALS1; reported 15 kDa, UniProt 14.7 kDa)
```
230 14.9
110 56.1
82 93.7
49 155.8
32 231
26 272.4
18 346.8
```
Target band distance: **377.1**

**13_ENO1_HPA_CAB018614.jpg** (ENO1; reported 49 kDa, UniProt 47.2 kDa)
```
250 45.1
130 67.6
95 97
72 124.5
55 155.1
36 209.1
28 246.6
17 322
11 377
```
Target band distance: **170.3**

**14_CAD_HPA_HPA065158.jpg** (CAD; reported 283 kDa, UniProt 243.0 kDa)
```
250 29.2
130 86
95 124.4
72 162.5
55 190.5
36 250.1
28 284.5
17 347.4
10 407.4
```
Target band distance: **18.5**

## Expected results
Entering the distances above, or clicking the same positions, should give these values; clicking by hand typically changes them by a few per cent.

| Image | Target | Expected Explorer result (point-to-point) | Straight-line check | Reported size | Theoretical mass |
|---|---|---|---|---|---|
| 01_PARK7_YCharOS_A0987.png | PARK7 | 23.1 kDa | 22.7 kDa | 20 kDa | 19.891 kDa |
| 02_CSNK2A1_YCharOS_ab76040.png | CSNK2A1 | 43.4 kDa | 45.0 kDa | 45 kDa | 45.144 kDa |
| 03_STXBP1_YCharOS_ab124920.png | STXBP1 | 67.4 kDa | 75.4 kDa | 67.5 kDa | 67.569 kDa |
| 04_MSN_YCharOS_MA5-32231.png | MSN | 69.4 kDa | 74.5 kDa | 68 kDa | 67.82 kDa |
| 05_NR3C1_YCharOS_12041.png | NR3C1 | 97.8 kDa | 105.8 kDa | 85.7 kDa | 85.659 kDa |
| 06_KIF5A_YCharOS_92872.png | KIF5A | 130.4 kDa | 139.9 kDa | 117.3 kDa | 117.378 kDa |
| 07_PLCG2_YCharOS_55512.png | PLCG2 | 144.9 kDa | 152.8 kDa | 148 kDa | 147.87 kDa |
| 08_RHOA_HPA_CAB005052.jpg | RHOA | 23.6 kDa | 21.8 kDa | 23 kDa | 21.768 kDa |
| 09_PKM_HPA_CAB019421.jpg | PKM | 60.0 kDa | 70.9 kDa | 58 kDa | 57.937 kDa |
| 10_HSP90AA1_HPA_CAB002058.jpg | HSP90AA1 | 91.8 kDa | 102.0 kDa | 95 kDa | 84.66 kDa |
| 11_MSH2_HPA_CAB009572.jpg | MSH2 | 112.7 kDa | 121.6 kDa | 113 kDa | 104.743 kDa |
| 12_LGALS1_HPA_CAB002157.jpg | LGALS1 | 15.5 kDa (extrapolated) | 12.1 kDa | 15 kDa | 14.716 kDa |
| 13_ENO1_HPA_CAB018614.jpg | ENO1 | 48.8 kDa | 56.6 kDa | 49 kDa | 47.169 kDa |
| 14_CAD_HPA_HPA065158.jpg | CAD | 282.8 kDa (extrapolated) | 239.4 kDa | 283 kDa | 242.984 kDa |

