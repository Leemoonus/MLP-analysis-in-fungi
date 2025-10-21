# 🔎 MLP-analysis-in-fungi
A python script that analyzes microsatellite length polymorphisms (MLP) in haploid and diploid fungi isolates to study genetic diversity and relationships. I used Nei's genetic distance to quantify genetic differences and UPGMA clustering to visualize phylogenetic relationships among the isolates.


---
## 📁 Data Description

The input dataset is an Excel file `(.xlsx)` where:

- Each row represents one fungal isolate (sample).

- The first column `(ID)` contains the isolate name or code.

- The remaining columns contain microsatellite allele lengths (in base pairs).

Depending on the ploidy of the organism:

- For haploid strains, there is one column per marker (e.g., Marker_A, Marker_B, Marker_C).

- For diploid strains, there are two columns per marker, representing the two alleles (e.g., Marker_A1, Marker_A2, Marker_B1, Marker_B2).

---
## 🔒 Data Availability
The original raw dataset used in this analysis cannot be shared publicly.
However, an example file (`GitHub_example_MLP.xlsx`) with a similar structure is provided for testing and demonstration purposes.
You can use this example file to reproduce the analysis steps and test the scripts.

---
## 🧰 Requirements
 Install required modules with:
 ```bash
 pip install -r requirements.txt
```
---
## 🔧 Usage
Run the program:
 ```bash
 MLP-Nei, UPGMA.py
```
---
