# Who took the measurements

We took no measurement ourselves. Everything here rests on the people who built and ran these telescopes and kept the archives open. Each entry says what we took, where from, and which sentence of thanks the source asks for.

Two marks say where a sentence comes from:

- *[page]* copied from the archive's own page.
- *[paper]* copied from a paper that used the same data, because we did not have the archive's own page on disk. Please check it against the archive before you print it.

"No sentence on disk" means that we did not find one. It does not mean that none is asked for.

## Telescopes in space

**TESS (NASA).** Light of stars and pieces of camera pictures, from the MAST archive. The light had been prepared by NASA's own pipeline (SPOC), by TESS-SPOC and by the Quick-Look Pipeline (QLP) of MIT.
*[paper]* "This paper includes data collected with the TESS mission, obtained from the Mikulski Archive for Space Telescopes (MAST) at the Space Telescope Science Institute (STScI)."
*[paper]* "We acknowledge the use of TESS High Level Science Products (HLSP) produced by the Quick-Look Pipeline (QLP) at the TESS Science Office at MIT, which are publicly available from the Mikulski Archive for Space Telescopes (MAST)."

**Gaia (ESA).** Raw star positions, rough star speeds, light, and tables of orbits and crossings from the fourth release (December 2026). Places and distances of stars from the third release. ESA gives Gaia's data under the license CC BY-NC 3.0 IGO: free with credit, but not for commercial use ([ESA's license page](https://www.cosmos.esa.int/web/gaia-users/license), read on 25 December 2026). There is no Gaia file in this folder. The tables do hold single values from Gaia, so that you can find each star: its number, place, distance and brightness, and in `data/gaia460_vetted.csv` the column `gaia_own_lap`. Those values stay under ESA's license.
*[paper]* "This work has made use of data from the European Space Agency (ESA) mission Gaia (https://www.cosmos.esa.int/gaia), processed by the Gaia Data Processing and Analysis Consortium (DPAC, https://www.cosmos.esa.int/web/gaia/dpac/consortium); funding for the DPAC has been provided by national institutions, in particular the institutions participating in the Gaia Multilateral Agreement."

**Hipparcos (ESA).** Star positions of about 1991, read through VizieR. No sentence on disk.

**SPHEREx (NASA).** Small pictures in about 100 colors, from the IRSA archive.
*[paper]* "This publication makes use of data products from the Spectro-Photometer for the History of the Universe, Epoch of Reionization and Ices Explorer (SPHEREx), which is a joint project of the Jet Propulsion Laboratory and the California Institute of Technology, and is funded by the National Aeronautics and Space Administration."

**WISE and NEOWISE (NASA).** Infrared brightness and places, from the IRSA archive, and the lists CatWISE and unWISE.
*[paper]* "This publication makes use of data products from the Wide-field Infrared Survey Explorer, which is a joint project of the University of California, Los Angeles, and the Jet Propulsion Laboratory/California Institute of Technology, funded by the National Aeronautics and Space Administration; and the Near-Earth Object Wide-field Infrared Survey Explorer (NEOWISE), which is a joint project of the Jet Propulsion Laboratory/California Institute of Technology and the University of Arizona."

**Euclid (ESA).** Lists and pictures of the release DR1.
*[paper]* "This work has made use of the Euclid DR1 data from the Euclid mission of the European Space Agency (ESA), 2026, https://doi.org/10.57780/esa-d079c51."

**James Webb Space Telescope (NASA, ESA, CSA).** Spectra as prepared by the DAWN JWST Archive (DJA).
*[paper]* "This work is based on observations made with the NASA/ESA/CSA James Webb Space Telescope."
*[paper]* "Some of the data products presented herein were retrieved from the Dawn JWST Archive (DJA)."

## Star speeds

**HARPS, ESPRESSO, CORALIE and others**, through the DACE archive in Geneva and the archive of the European Southern Observatory. The program numbers and the teams are in the column `who_measured` of `data/finds.csv`, where we know them.
*[paper]* "This publication makes use of The Data & Analysis Center for Exoplanets (DACE), which is a facility based at the University of Geneva dedicated to extrasolar planets data visualisation, exchange and analysis."
*[paper]* "This research has used data obtained from the ESO Science Archive Facility."

**NEID.**
*[paper]* "NEID is installed on the WIYN telescope, which is operated by the National Optical Astronomy Observatory, and the NEID archive is operated by the NASA Exoplanet Science Institute at the California Institute of Technology."

**Keck.**
*[paper]* "Data presented herein were obtained at the W.M. Keck Observatory, which is operated as a scientific partnership among the California Institute of Technology, the University of California, and the National Aeronautics and Space Administration."
*[paper]* "The authors recognize and acknowledge the significant cultural role and reverence that the summit of Maunakea has with the indigenous Hawaiian community, and that the W. M. Keck Observatory stands on Crown and Government Lands that the State of Hawaii is obligated to protect and preserve for future generations of indigenous Hawaiians."

**CARMENES, SOPHIE, ELODIE, FEROS, CHIRON, Lick, HATSouth and WASP.** Speeds and light that their teams published. No sentence on disk.

## Pictures and lists of the sky

**VISTA and UKIRT (UKIDSS)**, through the archives in Edinburgh. For the last round of cold failed stars we read the VISTA Hemisphere Survey (release 5) and UKIDSS through NOIRLab's Astro Data Lab. For that survey and for the Data Lab we have no sentence on disk.
*[paper]* "This publication makes use of data products from UKIDSS and VISTA. The UKIDSS project is defined in Lawrence et al. (2007). UKIDSS uses the UKIRT Wide Field Camera (WFCAM; Casali et al. (2007)) and a photometric system described in Hewett et al. (2006). The pipeline processing and science archive are described in Irwin (2008) and Hambly et al. (2008). The VISTA Data Flow System pipeline processing and science archive are described in Irwin et al. (2004), Hambly et al. (2008) and Cross et al. (2012)."

**UKIRT Hemisphere Survey.**
*[paper]* "This publication makes use of data products from the UKIRT Hemisphere Survey, which is a joint project of the United States Naval Observatory, the University of Hawaii Institute for Astronomy, the Cambridge University Cambridge Astronomy Survey Unit, and the University of Edinburgh Wide-Field Astronomy Unit (WFAU)."

**2MASS.**
*[paper]* "This publication makes use of data products from the Two Micron All Sky Survey, which is a joint project of the University of Massachusetts and the Infrared Processing and Analysis Center/California Institute of Technology, funded by the National Aeronautics and Space Administration and the National Science Foundation."

**Pan-STARRS.** The full text is at https://panstarrs.stsci.edu.
*[paper]* "This work makes use of data products from the Pan-STARRS1 Surveys (PS1)."

**Dark Energy Camera**, through NOIRLab. Many teams took these pictures for their own work, and some of our small worlds are dots in their backgrounds. Lists made from the pictures (NOIRLab Source Catalog, DELVE, the Dark Energy Survey, the Legacy Surveys) helped, too. The full text for the Legacy Surveys is at https://www.legacysurvey.org/acknowledgment.
*[paper]* "This research is based on data obtained from the Astro Data Archive at NSF NOIRLab."
*[paper]* "NOIRLab is operated by the Association of Universities for Research in Astronomy (AURA), Inc. under a cooperative agreement with the U.S. National Science Foundation."

**Mayall telescope on Kitt Peak**, through NOIRLab. Its pictures show the dots beside six of our stars. Other teams took them for their maps of the northern sky. No sentence on disk.

**Gemini South**, through the Canadian Astronomy Data Centre. Two programs of Siyi Xu's team took the pictures that show two of our pairs best: GS-2018B-FT-204 and GS-2019A-Q-404. No sentence on disk.

**Canada-France-Hawaii Telescope**, through the Canadian Astronomy Data Centre.
*[paper]* "Based on observations obtained with MegaPrime/MegaCam, a joint project of CFHT and CEA/DAPNIA."
*[paper]* "This research used the facilities of the Canadian Astronomy Data Centre operated by the National Research Council of Canada with the support of the Canadian Space Agency."

**KMTNet.** Light of stars that flared. Its rules say that the light of a year is open for papers after 1 July of the next year. Our events are from 2020, 2024 and 2025, so they are open. Please also cite: Kim, S.-L., Lee, C.-U., Park, B.-G., et al. 2016, "KMTNet: A Network of 1.6m Wide-Field Optical Telescopes Installed at Three Southern Observatories", JKAS, 49, 37.
*[page]* "This research has made use of publicly available data (https://kmtnet.kasi.re.kr/ulens/) from the KMTNet system operated by the Korea Astronomy and Space Science Institute (KASI) at three host sites of CTIO in Chile, SAAO in South Africa, and SSO in Australia. Data transfer from the host site to KASI was supported by the Korea Research Environment Open NETwork (KREONET)."

**OGLE and MOA.** We looked at their public light while we checked some events. OGLE asks for permission before its data are used in a publication, so none of its measurements are in this folder.

## Lists and services

**NASA Exoplanet Archive and ExoFOP.**
*[paper]* "This research has made use of the Exoplanet Follow-up Observing Program website and NASA Exoplanet Archive, which are operated by the California Institute of Technology, under contract with the National Aeronautics and Space Administration under the Exoplanet Exploration Program."

**SIMBAD, VizieR and the Washington Double Star Catalog.**
*[paper]* "This research has made use of the SIMBAD database and the VizieR catalogue access tool, operated at CDS, Strasbourg, France, and of the Washington Double Star Catalog maintained at the U.S. Naval Observatory."

**Minor Planet Center and JPL Horizons.**
*[paper]* "This research has made use of data and services provided by the International Astronomical Union's Minor Planet Center, and of the JPL Horizons and Small-Body Database services."

**SkyBoT (IMCCE, Paris).** It tells which known small bodies are in a picture. No sentence on disk.

**MOCA database.**
*[paper]* "This research made use of the Montreal Open Clusters and Associations (MOCA) database, operated at the Montréal Planétarium (J. Gagné 2024; J. Gagné et al. 2026)."

**The UltracoolSheet.**
*[paper]* "This work has benefited from The UltracoolSheet (Best et al., 2025) at http://bit.ly/UltracoolSheet, maintained by Will Best, Trent Dupuy, Michael Liu, Aniket Sanghi, Rob Siverd, and Zhoujian Zhang, and developed from compilations by Dupuy & Liu (2012), Dupuy & Kraus (2013), Deacon et al. (2014), Liu et al. (2016), Best et al. (2018), Best et al. (2021), Sanghi et al. (2023), and Schneider et al. (2023)."

**Candidate lists by other people.** Their names, dates and links are in `data/taken.csv` and in the column `list_status`. `data/gaia460_vetted.csv` repeats the short verdicts of Netanel Daniel, Ricardo Pinho, Mauricio Veiga, Rick Barber and Shikhar Sehgal, whose files are under CC BY 4.0, and of Sean Russell, whose files are under the MIT license. Martín Novoa's file does not allow commercial use, so we left those verdicts out of our table and give only the link.

## Programs by others

Our programs need these packages, which we did not copy: numpy, scipy, astropy, matplotlib, pandas, numba, pyerfa, pyarrow, datafusion, tess-point and VBMicrolensing (by Valerio Bozza and colleagues). The shapes of galaxies that we compared with come with the program EAZY.

## Terms

NASA's data are open to everybody with credit. Gaia's are free with credit to ESA/Gaia/DPAC, but not for commercial use (CC BY-NC 3.0 IGO, see above). We did not look up the exact license text of NOIRLab, the Canadian archive, JPL, SkyBoT and DACE. This folder holds none of their files, only our own numbers and a few star positions, distances and brightnesses. If you own data that we used and something here is wrong, please tell us and we will change it.
