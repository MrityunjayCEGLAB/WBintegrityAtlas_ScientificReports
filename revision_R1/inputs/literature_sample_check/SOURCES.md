# Sources for the literature sample check (top-40 flagged pairs)

All files were downloaded on 7 December 2026. PubMed abstracts (`.txt`) were retrieved through NCBI E-utilities (efetch, rettype=abstract). Full texts (`.xml`) are open-access PMC articles in JATS XML, retrieved through NCBI E-utilities (efetch, db=pmc) or the Europe PMC REST API (fullTextXML). The Cellosaurus entry was retrieved as the plain-text record (Cellosaurus is distributed under CC BY 4.0). No paywalled content was saved. Two quoted PMC author manuscripts (Noh et al. 2012, PMC3319841; Chen et al. 2013, PMC3805113) were read but not saved because they do not carry an open-access licence.

In the public repository: the open-access full texts (`.xml`; Creative Commons licences CC BY 2.0, 3.0 or 4.0, CC BY-NC 4.0 or CC BY-NC-ND 4.0, and for Liu et al. 2003 the BioMed Central licence permitting verbatim copying and redistribution) and the Cellosaurus record (CC BY 4.0) are stored unchanged. PubMed abstracts (`.txt`) are not redistributed; `fetch_sources.py` downloads them from the URLs below, and `73c_verify_literature_quotes.py` then checks every quoted statement against its source.

Naming: `<rank>_<GENE>_<cell line>_<FirstAuthor><year>.<ext>`.

| File | Source URL | Quoted in literature_check_top40.tsv |
|---|---|---|
| 1_NANOG_HEK293_MacKenzie2026.xml | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=13227211 | yes |
| 1_NANOG_HEK293_Ratnadiwakara2018.xml | https://www.ebi.ac.uk/europepmc/webservices/rest/PMC5963917/fullTextXML | yes |
| 2_MSH2_LNCaP_Alves2017.xml | https://www.ebi.ac.uk/europepmc/webservices/rest/PMC5351611/fullTextXML | yes |
| 2_MSH2_LNCaP_Leach2000.txt | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=11025778&rettype=abstract&retmode=text | yes |
| 3_GSTP1_LNCaP_Bossio2023.xml | https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10707055/fullTextXML | yes |
| 3_GSTP1_LNCaP_Lin2001.txt | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=11751372&rettype=abstract&retmode=text | yes |
| 4_APP_K-562_Delport2022.xml | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=9035151 | yes |
| 5_PTK2_HL-60_Finkelstein2000.txt | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=10620516&rettype=abstract&retmode=text | yes |
| 5_PTK2_HL-60_Wang2025.xml | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=11876187 | yes |
| 6_STK11_HeLa_Hawley2003.txt | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=14511394&rettype=abstract&retmode=text | yes |
| 6_STK11_HeLa_Wingo2009.txt | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=19340305&rettype=abstract&retmode=text | no (supporting) |
| 6_STK11_HeLa_Wingo2009.xml | https://www.ebi.ac.uk/europepmc/webservices/rest/PMC2660434/fullTextXML | yes |
| 7_TIMP1_LNCaP_Gong2015.txt | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=25560638&rettype=abstract&retmode=text | yes |
| 7_TIMP1_LNCaP_Moroz2013.xml | https://www.ebi.ac.uk/europepmc/webservices/rest/PMC3875555/fullTextXML | yes |
| 7_TIMP1_LNCaP_Venkatesan2018.xml | https://www.ebi.ac.uk/europepmc/webservices/rest/PMC5981265/fullTextXML | yes |
| 9_YAP1_K-562_Li2016.xml | https://www.ebi.ac.uk/europepmc/webservices/rest/PMC5012077/fullTextXML | yes |
| 9_YAP1_K-562_Mannion2024.xml | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=10880945 | yes |
| 9_YAP1_K-562_Panyajai2025.xml | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=11869560 | yes |
| 10_JAK1_LNCaP_Danziger2018.xml | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=5797546 | yes |
| 10_JAK1_LNCaP_Dunn2005.txt | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=15833880&rettype=abstract&retmode=text | yes |
| 11_CASP8_SH-SY5Y_Locquet2021.xml | https://www.ebi.ac.uk/europepmc/webservices/rest/PMC8134575/fullTextXML | yes |
| 12_RUNX1_SH-SY5Y_Hong2020.xml | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=7082942 | yes |
| 14_TGFB1_LNCaP_Gorodetska2025.xml | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=11931756 | yes |
| 15_STAT6_LNCaP_Das2007.txt | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=17705178&rettype=abstract&retmode=text | yes |
| 15_STAT6_LNCaP_Nappo2017.xml | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=5523058 | yes |
| 16_ANXA2_LNCaP_Liu2003.txt | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=12962548&rettype=abstract&retmode=text | no (supporting) |
| 16_ANXA2_LNCaP_Liu2003.xml | https://www.ebi.ac.uk/europepmc/webservices/rest/PMC200965/fullTextXML | yes |
| 16_ANXA2_LNCaP_Mirzakhani2025.xml | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=12602616 | yes |
| 17_IKBKE_SH-SY5Y_Chang2021.xml | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=8172566 | yes |
| 18_NR3C1_LNCaP_Bennett2023.txt | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=36372008&rettype=abstract&retmode=text | no (supporting) |
| 18_NR3C1_LNCaP_Hoshi2021.xml | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=8088914 | yes |
| 18_NR3C1_LNCaP_Sanchez-Hernandez2023.xml | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=10453226 | yes |
| 18_NR3C1_LNCaP_Yemelyanov2007.txt | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=17016446&rettype=abstract&retmode=text | yes |
| 19_CD44_LNCaP_Bhagirath2020.xml | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=7771715 | yes |
| 19_CD44_LNCaP_Lou1999.txt | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=10344738&rettype=abstract&retmode=text | yes |
| 19_CD44_LNCaP_Verkaik1999.txt | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=9935187&rettype=abstract&retmode=text | yes |
| 20_CDK6_LNCaP_Chen2022.xml | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=9250190 | yes |
| 20_CDK6_LNCaP_Friedemann2018.xml | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=6267604 | yes |
| 20_CDK6_LNCaP_Vetrichelvan2021.xml | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=8476002 | yes |
| 21_TJP1_JURKAT_Basu2023.xml | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=10135648 | yes |
| 22_SRC_HL-60_Gee1986.txt | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=2425362&rettype=abstract&retmode=text | yes |
| 22_SRC_HL-60_Jeschke1998.txt | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=9844106&rettype=abstract&retmode=text | yes |
| 22_SRC_HL-60_Xu2018.xml | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=5933793 | yes |
| 24_CCND1_MOLT-4_Fischer2021.xml | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=8280061 | yes |
| 26_TNFRSF10B_MOLT-4_Wudtiwai2011.xml | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=3281787 | yes |
| 27_SDC1_JURKAT_Herbener2018.xml | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=5908158 | yes |
| 27_SDC1_JURKAT_Ndacayisaba2022.xml | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=9139906 | yes |
| 30_ETS1_MCF-7_Dhara2025.xml | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=12559323 | yes |
| 30_ETS1_MCF-7_Wei2014.xml | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=3995875 | yes |
| 31_LGALS3_LNCaP_Ellerhorst2002.txt | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=11757037&rettype=abstract&retmode=text | yes |
| 31_LGALS3_LNCaP_Pacis2000.txt | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=10881021&rettype=abstract&retmode=text | yes |
| 32_BCL6_SH-SY5Y_Lin2023.xml | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=10746944 | yes |
| 33_TP53_HL-60_Cellosaurus2026.txt | https://www.cellosaurus.org/CVCL_0002.txt | yes |
| 33_TP53_HL-60_Wolf1985.txt | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=2858093&rettype=abstract&retmode=text | yes |
| 34_MET_SH-SY5Y_Chilamakuri2024.xml | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=11510580 | yes |
| 34_MET_SH-SY5Y_Crosswell2009.xml | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=2790467 | yes |
| 35_PRKCA_U-937_Manzel1997.txt | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=9225067&rettype=abstract&retmode=text | yes |
| 35_PRKCA_U-937_Song2015.xml | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=4519053 | yes |
| 36_HMOX1_K-562_Alves2011.txt | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=21765894&rettype=abstract&retmode=text | no (supporting) |
| 36_HMOX1_K-562_Alves2011.xml | https://www.ebi.ac.uk/europepmc/webservices/rest/PMC3135583/fullTextXML | yes |
| 36_HMOX1_K-562_Bahmani2011.txt | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=23115410&rettype=abstract&retmode=text | yes |
| 36_HMOX1_K-562_DiGiacomo2026.xml | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=12937693 | no (supporting) |
| 37_IRS1_HUVEC-TERT2_Chen2026.xml | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=13156736 | yes |
| 37_IRS1_HUVEC-TERT2_Federici2004.txt | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=14707024&rettype=abstract&retmode=text | yes |
| 38_MGMT_U-87MG_Gong2022.xml | https://www.ebi.ac.uk/europepmc/webservices/rest/PMC9622861/fullTextXML | yes |
| 38_MGMT_U-87MG_Wang2017.xml | https://www.ebi.ac.uk/europepmc/webservices/rest/PMC5562912/fullTextXML | yes |
| 39_TIMP2_K-562_Huang2017.txt | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=28035415&rettype=abstract&retmode=text | yes |
| 40_ERBB2_U-937_Wang2022.xml | https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=9554095 | yes |
