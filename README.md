# Old catalogs comparison

💻 This repository contains some algorithms to compare old catalogs in order to detect typo errors during the transcription from original printed catalogs to digital ones, particularly the Durchmusterungs.
Catalogs are in the [cat](cat) folder.

✏️ The main comparison is given between Cordoba Durchmusterung (CD) and Positions and Proper Motions (PPM) catalogs, but other "experiments" are performed between other catalogs.
The comparison consists of computing the angular distance between the position of a star in both catalogs, and log those cases where it exceeds a given threshold. Also, the difference between visual magnitude is logged.
The threshold used for comparing CD and PPM is 2 arcmin, and for magnitude is 1.5 units.
The hypothesis is that, since the cross-identifications between both catalogs were also transcribed from older documents, it provides an independent matching between both catalogs (i.e. the cross-identification does not come from the comparison between the digital version of the Durchmusterung and the target catalog, but from a man-made identification between the printed version and the target catalog).

### Algorithm

📄 The greedy approach considers two catalogs, the source (e.g. CD) and the target (e.g PPM).
In the first place, all stars from the target catalog having a cross-identification between both catalogs are considered. Then, coordinates are precessed to the epoch of the source catalog (e.g from J2000 to B1875) and corrected by proper motion.
The resulting coordinates are compared to those from the source catalog.
If the angular distance exceeds a given threshold, a warning is generated, with the data of that star in the source catalog in the format
used in its printed form. Also, the page of the printed catalog is
estimated.
One can compare these data against the real printed catalog, in order to
find typo errors during the creation of the digital version of BD or CD.
Results and logs are in the [results](results) folder.

🤓 Another more complex approach for making cross-identifications is explained [here](likelihood/README.md) but it is more experimental and not used for typo corrections. It models the cross-identification problem as a Maximum Weighted Matching Problem where the goal is to maximize the joint likelihood, taking into account both the angular distance and the magnitude difference.

### Limitations of the approach

🛑 On the one hand, only typo mistakes that leads to an excess in the thresholds can be corrected. For instance, a threshold of 0.5 for magnitudes will find some errors in the first digit of them (e.g. if the value reported is 8.8 but the real is 9.3) and will skip some others (e.g. if the real is 9.1), however mistakes in the second digit will not be found. Naturally, one can reduce the threshold to raise the number of hits, but at the expense of greatly increasing the number of false-positives (see Experiment 2 in the results folder).

✋ On the other hand, the approach is limited to the cross-identified stars. In the case of CD, from a total of 613778 stars, only 171303 have useful cross-identifications with PPM. That means that there are roughly 72% of stars in the CD digital catalog that the algorithm does not explore.  

### Comparison schemes

- *compare_ppm*: Compares CD and PPM (from declination -23 to south pole)
- *compare_ppm_bd*: Compares BD and PPM (only Vol 1, from declination -1 to +19)
- *compare_sd*: Compares CD and SD (declination -22), through catalog 4005
- *compare_cpd*: Compares CD and CPD, through catalogs 4005 or 4011
- *compare_agk*: Compares CD and AGK (Cordoba A, B and C, from declination -22 to -37)

### Other experiments

- *cross_gc*: Cross-identifies curated CD and GC (Argentine General Catalog) and compares them
- *cross_north*: Cross-identifies lower hierarchy catalogs, mostly north
- *cross_south*: Cross-identifies lower hierarchy catalogs, mostly south
- *compare_cd*: Logs differences between two digital versions of CD
- *cross_txt*: Fits (by least squares) magnitude scales
- *gen_tycho2_north* and *gen_tycho2_south*: See README in [tycho2](tycho2) folder, also see the [gallery](gallery) folder
- Python scripts: *find_const*, *gen_atlas*, *gen_ppm_hd* and *keep_nearest*, *cross_likelihood*
(you can see description of them in the comments of their source code).
- Folder *cd*: Contains footnote extractions from CD (color and double stars). Declinations -22 to -24 were manually extracted, while -25 to -31 were extracted by IA, see [findings.md](scans/findings.md). Subsequently, additional entries found in the corrigenda to Volume XVIII (pg. LIV–LVI) were added.
- Folder *scans*: Contains Python scripts and scan extractions from CD (footnotes) and GC (references), see [findings.md](scans/findings.md).
- Folder *estim*: Unrelated project having a calibration pipeline in
Python for doing photometry, see [README.md](estim/README.md).

### Requirements

🚰 Sources of WCSTools 3.9.7 from http://tdc-www.harvard.edu/wcstools should be downloaded to wcstools-3.9.7 folder, and compiled.
The routine "wcsconp" is used for transforming coordinates.

🚰 Optionally, the GSC catalog can be placed in the gsc folder (region files in gsc/N0000 ... gsc/S8230 and
gsc/bin/regions.bin). The Makefile detects it and enables GSC searches (used as a fallback when no PPM star
is near a target); otherwise the tools are compiled and run without GSC searches. The GSC tool sources and
binary (gsc/src, gsc/bin/gsc) are only needed if GSC_TOOL is selected in find_gsc.cpp.

🚰 *gen_tycho2* tools require having Tycho-2 catalog, see the
Instructions [here](tycho2/README.md).

### Mean accuracy of catalogues

🔭 When comparing different old catalogues with PPM, an accuracy can be computed
by assuming that the PPM star, corrected by proper motion, has the real coordinates
in the target epoch (19th. century). Below there are two tables with a row
per catalog: 3rd. column is the epoch of the target catalog, 4th. column
is the number of stars cross-identified between PPM and the target catalog, and 5th. column reports the accuracy in arcseconds.

📓 In this table, identifications are direct from PPM source:
| Abbrev. | Catalog | Epoch | Stars | RMSE |
| --- | --- | --- | --- | --- |
| BD | Bonner Durchmusterung (1st. vol) | 1855 | 63034 | 35.99 |
| CD | Cordoba Durchmusterung | 1875 | 172068 | 20.48 |
| CD | Cordoba Durchmusterung (1st. vol) | 1875 | 40832 | 24.00 |

📓 In this table, identifications arise from small angular distances
(below a given threshold) between PPM stars and the target catalog. Some
of them (Weiss and Stone) are also used for obtaining the number of other
catalogs (OA and Lacaille):
| Abbrev. | Catalog | Epoch | Stars | RMSE |
| --- | --- | --- | --- | --- |
| UA | Uranometría Argentina | 1875 | 8381 | 5.87 |
| GC | Catálogo General Argentino | 1875 | 31706 | 1.96 |
| G2 | Segundo Cat. General Argentino | 1900 | 5357 | 2.84 |
| T 1881 | Resultados XV, pg. 55-74 | 1881 | 739 | 2.52 |
| T 1882 | Resultados XV, pg. 140-164 | 1882 | 1266 | 2.43 |
| T 1883 | Resultados XV, pg. 181-184 | 1883 | 161 | 2.61 |
| T 1884 | Resultados XV, pg. 232-249 | 1884 | 658 | 1.99 |
| Lal | Lalande | 1800 | 47000 | 7.35 |
| T | Taylor General Catalogue | 1835 | 10944 | 4.19 |
| OA | Oeltzen-Argelander (North) | 1842 | 25852 | 3.73 |
| W | Weiss / Oeltzen-Argelander (South) | 1850 | 18011 | 4.66 |
| WB | Weisse | 1825 | 31022 | 7.52 |
| St | Stone | 1880 | 12414 | 1.48 |
| U | Yarnall-Frisby USNO 3rd. edition | 1860 | 10495 | 2.71 |
| G | Gilliss (16748 stars) | 1850 | 15773 | 2.87 |
| G | Gilliss (1963 stars) | 1850 | 1887 | 3.69 |
| B | Brisbane | 1825 | 6570 | 21.99 |
| BAC | British Association Catalogue | 1850 | 8205 | 10.62 |

Note: "OA" and "G" are abbreviations used in more than one catalog (Oeltzen-Argelander North and South, and Gilliss catalogs, resp.).

### Wishlist

- Use the likelihood approach instead of the greedy for all cross-identifications.
- Correct typo errors in all CD catalogs.
- The supplementary letter of BD/SD/CD designations is ignored. Same for 1/2 stars in GC. Revise how to introduce them.

### Bibliography

- Severin D. E., Sevilla D. J. (2015) Development of a new digital version of "Cordoba Durchmusterung" stellar catalog. Revista Académica Electrónica de la UNR 15 (8), pg. 2250-2260.
https://rephip.unr.edu.ar/server/api/core/bitstreams/0362c1df-b472-4216-99fe-46c7f135921a/content 
- Severin D. E. (2018) Cross-identification of stellar catalogs with multiple stars: Complexity and Resolution. Electronic Notes in Discrete Mathematics 69, pg 29-36.
https://doi.org/10.1016/j.endm.2018.07.005
- Severin, D. E. (2018) Cross-identification between Cordoba Durchmusterung catalog (declinations -22, -23 and -24) and PPMX catalog, Mendeley Data, V1.
 http://dx.doi.org/10.17632/5wwwtv7c8c.1


Enjoy! 🤗

Daniel Severin.-