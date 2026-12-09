********************************************************************************************************
* BLIND SPOTS ON WESTERN BLOTS: A META-RESEARCH STUDY HIGHLIGHTING OPPORTUNITIES TO IMPROVE FIGURES AND METHODS REPORTING
* Last updated: 2022/04/03
********************************************************************************************************

This dataset contains the abstraction data and Python codes for analysis and visualzation for the article "Blind spots on western blots: a meta-research study highlighting opportunities to improve figures and methods reporting ".


********************************************************************************************************
Contact
********************************************************************************************************

* Dr. Tracey Weissgerber (Corresponding author)

BIH QUEST Center for Responsible Research, 
Berlin Institute of Health at Charité Universitätsmedizin Berlin  

tracey.weissgerber@bih-charite.de


* Jeehye An (Data analyst)

Berlin School of Mind and Brain, 
Humboldt-Universität zu Berlin

anjeehye1@gmail.com


********************************************************************************************************
List of content
********************************************************************************************************

README.txt:						(this file)

data_screening.csv:				contains screening information. Indicates whether a blot was detected by the automated tool, or whether the article was excluded based on manual screening criteria.

data_Images.csv:				contains abstraction data for western blot image display and data presentation. This file only contains articles that were included after intial screening (as indicated in data_screening.csv). 

data_Methods.csv:				contains abstraction data for western blot methods reporting. This file only contains articles that were included after intial screening (as indicated in data_screening.csv). 

data_analysis_Images.ipynb:		Jupyter notebook file containing code to generate figures for Western blot image display and data presentation (Fig 3 in manuscript).

data_analysis_Methods.ipynb:	Jupyter notebook file containing code to generate figures for Western blot methods reporting (Fig 4 in manuscript).


********************************************************************************************************
Data-specific information, in the following format:
[Variable name]: [Description]
	- [Allowed values]
********************************************************************************************************

File: data_screening.csv
------------------------
doi: doi of article  
pmid: PubMed ID (pmid) of article  
Field: Field of study 
	- neurosci = Neurosciences; cellbio = Cell biology
has_blot: Whether a blot or a gel was detected by the automated tool
	- TRUE; FALSE
Include_Img: Do we include this paper in the study?  
	- 1 = Yes; 0 = No
ExclReason_Img: If the paper is excluded, what is the reason?  
	- 21 = No blot; 22 = No western blot; 23 = Not full-length original research; 99 = NA


File: data_Images.csv
------------------------
doi: doi of article   
pmid: PubMed ID (pmid) of article   
Field: Which field of study does the paper belong to? 
	- neurosci = Neurosciences; cellbio = Cell biology
Include_Img: Do we include this paper in the study? 
	- 1 = Yes
ExclReason_Img: If the paper is excluded, what is the reason?
	- 99 = NA
Cut: Are the blots in the paper presented as smaller crops of a full-length blot?
	- 2 = All blots; 1 = Some blots; 0 = No blot
MWM: Do the blots have a molecular weight marker? 
	- 2 = All blots; 1 = Some blots; 0 = No blot
MWL: Do the blots have a molecular weight label?  
	- 2 = All blots; 1 = Some blots; 0 = No blot
MWL_MoreT1: Do the blots have more than one molecular weight label?
	- 2 = All blots; 1 = Some blots; 0 = No blot
MWL_At-Prot: Do the blots have the molecular weight label consistently and only directly at the protein of interest band?
	- 1 = Yes; 0 = No; 88 = Not clear; 99 = NA
Graph: Is there a western blot-associated graph?
	- 1 = Yes; 0 = No
BarGraph: Are plain bar graphs used to present western blot data?
	- 1 = Yes; 0 = N0; 99 = NA
DotPlot: Are dot plots or other graphs combined with dot plots? 
	- 1 = Yes; 0 = N0; 99 = NA
LargeSampleGraph: Are large sample size graphs - that are not combined with dot plots - used to visualize western blot data? 
	- 1 = Yes; 0 = N0; 99 = NA
Other_graphs: Are western blot quantification data presented in a graph that does not fall into previous categories?
	- 1 = Yes; 0 = N0; 99 = NA
ExtSupp: Do any of the main figure western blots have a more extensive version provided in the supplement?
	- 1 = Yes; 0 = No; 99 = NA
FullSupp: Is/are the extended version(s) of the cropped blot(s) full-length? 
	- 2 = All blots; 2 = Some blots; 0 = No blot; 99 = NA 
SuppMWM: Do the extended versions of blots have molecular weight markers? 
	- 2 = All blots; 2 = Some blots; 0 = No blot; 99 = NA


File: data_Methods.csv
------------------------
doi: doi of article  
pmid: PubMed ID (pmid) of article  
Field: Field of study 
	- neurosci = Neurosciences; cellbio = Cell biology
Include_Img: Do we include this paper in the study?  
	- 1 = Yes
ExclReason_Img: If the paper is excluded, what is the reason?  
	- 99 = NA
Shortcut: Is there any shortcut citation in the reporting of the western blot methods?  
	- 1 = Yes; 0 = No
ProtConc: Do the authors report any information on how much protein was loaded on the gel for electrophoresis?  
	- 1 = Yes; 0 = No
ProtConc_exact: How is the amount of protein loaded on the gel reported?  
	- 12 = Exact value; 11 = Combination of exact values and ranges; 10 = A range of values; 99 = NA
BlockTyp: Is the type of blocking reagent reported?  
	- 2 = All blots; 1 = Some blots; 0 = No blot
BlockConc: Is the concentration* of the blocking reagent reported?  
	- 2 = All blots; 1 = Some blots; 0 = No blot
BlockDur: Is the duration of the membrane blocking reported?  
	- 2 = All blots; 1 = Some blots; 0 = No blot
Pab_Source: Is the source of the primary antibody reported?  
	- 2 = All blots; 1 = Some blots; 0 = No blot
Pab_CatNr: Is the catalog number of the (commercially produced) primary antibody reported?  
	- 2 = All blots; 1 = Some blots; 0 = No blot
Pab_RRID: Is the RRID of the primary antibody reported?  
	- 2 = All blots; 1 = Some blots; 0 = No blot
Pab_Dil: Is the dilution of the primary antibody reported?  
	- 2 = All blots; 1 = Some blots; 0 = No blot
Pab_Duration: Is the duration of the incubation with primary antibody reported?  
	- 2 = All blots; 1 = Some blots; 0 = No blot
Pab_Temp: Is the temperature at which incubation with primary antibody was carried out reported?  
	- 2 = All blots; 1 = Some blots; 0 = No blot
Sab_Source: Is the source of the secondary antibody reported?  
	- 2 = All blots; 1 = Some blots; 0 = No blot
Sab_CatNr: Is the catalog number of the (commercially produced) secondary antibody reported?  
	- 2 = All blots; 1 = Some blots; 0 = No blot
Sab_RRID: Is the RRID of the secondary antibody reported?  
	- 2 = All blots; 1 = Some blots; 0 = No blot
Sab_Dil: Is the dilution of the secondary antibody reported?  
	- 2 = All blots; 1 = Some blots; 0 = No blot
Sab_Duration: Is the duration of the incubation with secondary antibody reported?  
	- 2 = All blots; 1 = Some blots; 0 = No blot
Sab_Temp: Is the temperature at which incubation with secondary antibody was carried out reported?  
	- 2 = All blots; 1 = Some blots; 0 = No blot
LotNr: Are any lot numbers reported for antibodies?  
	- 1 = Yes; 0 = No