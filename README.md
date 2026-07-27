# BridgeDeckDamageAnalysis
Generates a structured damage matrix for a bridge deck from an IFC model, combining crack and GPR-defect data into a per-cell damage index with historical progression tracking. The script reads an existing IFC bridge model, extracts the deck geometry, overlays a configurable grid, and computes damage metrics per cell based on detected cracks (`IfcSurfaceFeature`) and subsurface GPR defects (`IfcBuildingElementProxy`). Results are exported as CSV files, an updated IFC model with colored damage cells, and a 2D damage map plot.

## Requirements

* Python 3.9+
* numpy
* pandas
* matplotlib
* trimesh
* scipy
* shapely
* ifcopenshell

Install dependencies:
```bash
pip install numpy pandas matplotlib trimesh scipy shapely ifcopenshell
```

## Input Data

* An existing `.ifc` bridge model containing:
  * An `IfcSlab` representing the central deck.
  * Optional `IfcSurfaceFeature` entities representing surface cracks.
  * Optional `IfcBuildingElementProxy` entities with "gpr" in their name, representing subsurface GPR-detected defects.

## Processing Pipeline

1. **Load IFC model** – opens the bridge model and configures world-coordinate geometry settings.
2. **Select deck** – locates the central deck slab by name.
3. **Compute bounding box and thickness** – derives deck dimensions and thickness from its geometry.
4. **Extract real deck polygon** – computes the convex hull of the deck footprint in plan view.
5. **Extract defects** – separates surface cracks (`IfcSurfaceFeature`) from subsurface GPR defects (`IfcBuildingElementProxy`).
6. **Voxelize GPR defects** – converts each defect mesh into a filled voxel grid for volume estimation.
7. **Generate grid** – builds a regular cell grid clipped to the real deck polygon.
8. **Compute damage per cell**:
   * Crack length inside each cell, based on segment-cell intersection.
   * Defect volume inside each cell, based on voxel-cell intersection.
   * Normalized volume ratio per cell.
9. **Compute damage index** – combines crack and volume metrics into a per-cell damage index, including progression tracking against historical values stored in the IFC properties.
10. **Export CSV** – saves the per-cell damage matrix (`matriz_dano.csv`).
11. **Update IFC** – creates or updates `IfcBuildingElementProxy` cells (`DamageCell_X`) with extruded geometry, damage/progression properties (`Pset_DamageAnalysis`), and color-coded surface styles based on damage severity.
12. **Export structured 2D matrix** – saves a grid-indexed damage matrix (`matriz_2D_estructurada.csv`) and a global damage index (`indice_global.csv`).
13. **Visualize** – plots a color-coded 2D map of the combined damage index across the deck.

## Usage

1. Update the configuration section in the script:
   * `IFC_PATH` – path to the input IFC bridge model.
   * `CELL_SIZE` – grid cell size in meters.
   * `CSV_OUTPUT` – output CSV filename for the damage matrix.
   * `OUTPUT_IFC` – output filename for the updated IFC model.
2. Run the script:
```bash
python MatrizdedañoFinalFinalFinal.py
```
3. The script will generate:
   * `matriz_dano.csv` – per-cell damage matrix (length, volume, ratio).
   * `matriz_2D_estructurada.csv` – structured 2D damage matrix.
   * `indice_global.csv` – global deck damage index.
   * `IFC_Damage_Analysis.ifc` – updated IFC model with damage cells, properties, and color-coded severity.
   * A visual plot of the combined damage index map.

## Contributors
Special thanks to the people who contributed to the context and development of this work:

* [Mercedes Solla](https://orcid.org/0000-0003-1042-4985) - Concept Developer and Project Coordinator
* [Jesús Balado](https://orcid.org/0000-0002-3758-3102) - Concept developer

## Funding and Resources
This work has received financial support by the OVERSIGHT project (PID2022-138526OB-I00), funded by MICIU/AEI/10.13039/501100011033/FEDER, UE. S. Calvar and M. Solla acknowledge the financial support provided by the RADAR-EYE project (CNS2024-154766) funded by MICIU/AEI/10.13039/501100011033.  J. Balado acknowledges the grant RYC2022-038100-I funded by MICIU/AEI/10.13039/501100011033 and by ESF +. The authors would like to thank Alex Novo from Screening Eagle for providing the GPR data acquired with PROCEQ GS9000.
