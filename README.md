Python based DCCM using simulation trajectories
# Dynamic Cross-Correlation Matrix (DCCM) Analysis – Cognate Protein

## 1. Objective

Dynamic Cross-Correlation Matrix (DCCM) analysis was performed to investigate correlated and anti-correlated residue motions in the cognate protein during molecular dynamics simulation.

The analysis was performed using the **Bio3D package in R**.

## 2. Software installation

### Step 1: Install R

Download and install R from:

https://cran.r-project.org/

### Step 2: Install RStudio

Download and install RStudio Desktop from:

https://posit.co/download/rstudio-desktop/

Open RStudio after installing R.

### Step 3: Install the required R packages

Enter the following commands in the RStudio Console:

```r
install.packages("bio3d")
install.packages("lattice")
```

Load the packages:

```r
library(bio3d)
library(lattice)
```

## 3. Trajectory preparation

The GROMACS trajectory (`.xtc`) and reference structure (`.pdb`) were prepared using MDAnalysis.

Bio3D's `read.dcd()` function reads DCD trajectory files. Therefore, the cognate trajectory was converted to DCD format.

The following Python script extracts C-alpha atoms from the cognate protein and writes matching PDB and DCD files.

```python
import MDAnalysis as mda

u = mda.Universe("cognate_protein.pdb", "cognate_trajectory.xtc")

ca = u.select_atoms("protein and name CA")

with mda.Writer("cognate_CA.pdb", n_atoms=ca.n_atoms) as pdb_writer:
    pdb_writer.write(ca)

with mda.Writer("cognate_CA.dcd", n_atoms=ca.n_atoms) as dcd_writer:
    for ts in u.trajectory:
        dcd_writer.write(ca)
```

The resulting files are:
- `cognate_CA.pdb`
- `cognate_CA.dcd`

## 4. DCCM calculation using Bio3D

Set the working directory to the folder containing the prepared files.

```r
setwd("D:/DCCA_Analysis/Cognate")
```

Read the reference protein structure:

```r
pdb <- read.pdb("cognate_CA.pdb")
```

Read the DCD trajectory:

```r
trj <- read.dcd("cognate_CA.dcd")
```

Fit the trajectory to the reference structure:

```r
xyz <- fit.xyz(
    fixed = pdb$xyz,
    mobile = trj
)
```

Calculate the dynamic cross-correlation matrix:

```r
cij <- dccm(xyz)
```

## 5. DCCM visualization

Generate the DCCM heatmap:

```r
plot.dccm(
    cij,
    contour = FALSE,
    col.regions = bwr.colors(200),
    at = seq(-1, 1, by = 0.01),
    xlab = "Residue",
    ylab = "Residue",
    main = "DCCM – Cognate Protein"
)
```

## 6. Save the DCCM figure

Save the heatmap in TIFF format at 300 DPI:

```r
tiff(
    "Cognate_DCCM.tif",
    width = 6,
    height = 6,
    units = "in",
    res = 300
)

plot.dccm(
    cij,
    contour = FALSE,
    col.regions = bwr.colors(200),
    at = seq(-1, 1, by = 0.01),
    xlab = "Residue",
    ylab = "Residue",
    main = "DCCM – Cognate Protein"
)

dev.off()
```

## 7. Interpretation

The DCCM heatmap represents correlations between the displacement vectors of protein residues.

- **Positive correlation (red):** Residues exhibit correlated motions.
- **Negative correlation (blue):** Residues exhibit anti-correlated motions.
- **Near-zero correlation (white):** Residues show weak or negligible correlated motion.
- **Diagonal:** Represents self-correlation of individual residues.

## 8. Output

The analysis generates:

`Cognate_DCCM.tif`

This figure represents the dynamic cross-correlation pattern of the cognate protein during the molecular dynamics trajectory.
![Cognate Protein DCCM](DCCM%20cognate.png)
## References

1. Grant BJ, Rodrigues APC, ElSawy KM, McCammon JA, Caves LSD. Bio3d: an R package for the comparative analysis of protein structures. *Bioinformatics*. 2006;22(21):2695–2696.
2. Bio3D documentation: https://thegrantlab.org/bio3d/

