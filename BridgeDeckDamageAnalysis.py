import os
from datetime import datetime
import ifcopenshell
import ifcopenshell.geom
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import trimesh
from matplotlib.path import Path
from scipy.spatial import ConvexHull
from shapely.geometry import Polygon


# =========================
# CONFIGURACIÓN
# =========================

IFC_PATH = r"C:\Users\Sofia\OneDrive - Universidade de Vigo\TRABAJO\ARTICULO 2 PUENTE A CORUNA\DETERIORATION MAP GPR\bridge_with_gpr_defect.ifc"
CELL_SIZE = 0.25  # metros
CSV_OUTPUT = "matriz_dano.csv"
OUTPUT_IFC = "IFC_Damage_Analysis.ifc"

# =========================
# CARGA IFC
# =========================

ifc = ifcopenshell.open(IFC_PATH)

settings = ifcopenshell.geom.settings()
settings.set(settings.USE_WORLD_COORDS, True)

# =========================
# SELECCIÓN DECK CENTRAL
# =========================

deck = None
for slab in ifc.by_type("IfcSlab"):
    if slab.Name == "Suelo:Suelo 1:3405":
        deck = slab
        break

if deck is None:
    raise Exception("Deck central no encontrado")

shape = ifcopenshell.geom.create_shape(settings, deck)
deck_shape = shape.geometry

# =========================
# BOUNDING BOX Y ESPESOR
# =========================

verts = np.array(deck_shape.verts).reshape(-1, 3)
xmin, ymin, zmin = verts.min(axis=0)
xmax, ymax, zmax = verts.max(axis=0)
deck_thickness = zmax - zmin

# =========================
# POLIGONO REAL DEL DECK (PLANTA)
# =========================

deck_xy = verts[:, :2]

hull = ConvexHull(deck_xy)
polygon_points = deck_xy[hull.vertices]

deck_polygon = Polygon(polygon_points)

# =========================
# EXTRAER DEFECTOS
# =========================

surface_features = ifc.by_type("IfcSurfaceFeature")
proxies = ifc.by_type("IfcBuildingElementProxy")

deep_shapes = []
crack_shapes = []

# GRIETAS (IfcSurfaceFeature)
for feat in surface_features:
    shape = ifcopenshell.geom.create_shape(settings, feat)
    verts_feat = np.array(shape.geometry.verts).reshape(-1, 3)
    crack_shapes.append(verts_feat)

# DEFECTOS GPR (IfcBuildingElementProxy)
for feat in proxies:
    if feat.Name and "gpr" in feat.Name.lower():
        shape = ifcopenshell.geom.create_shape(settings, feat)
        verts_feat = np.array(shape.geometry.verts).reshape(-1, 3)
        faces_feat = np.array(shape.geometry.faces).reshape(-1, 3)

        mesh = trimesh.Trimesh(
            vertices=verts_feat,
            faces=faces_feat,
            process=False
        )

        deep_shapes.append(mesh)

# =========================
# PREVOXELIZACIÓN (NUEVO)
# =========================
VOXEL_SIZE = 0.015 
voxelized_points = []

for mesh in deep_shapes:
    vg = mesh.voxelized(pitch=VOXEL_SIZE)
    vg = vg.fill()  # 🔴 CRÍTICO

    voxelized_points.append(vg.points)        

# =========================
# DEBUG VOXEL (AÑADIR AQUÍ)
# =========================

print("\n--- DEBUG VOXEL ---")

total_voxels = sum(len(p) for p in voxelized_points)
print("Total voxel centers:", total_voxels)
print("Volumen voxel bruto:", total_voxels * VOXEL_SIZE**3)

# =========================
# UNIFICAR VOXELS (EVITAR DOBLE CONTEO)
# =========================

voxel_centers = []

for points in voxelized_points:
    for p in points:
        voxel_centers.append(p)

# =========================
# GENERAR CUADRÍCULA RECORTADA AL POLIGONO REAL
# =========================

grid_data = []
cell_id = 0

xmin_d, ymin_d = deck_xy.min(axis=0)
xmax_d, ymax_d = deck_xy.max(axis=0)

x = xmin_d
while x < xmax_d:
    y = ymin_d
    while y < ymax_d:

        # celda cuadrada teórica
        cell_square = Polygon([
            (x, y),
            (x + CELL_SIZE, y),
            (x + CELL_SIZE, y + CELL_SIZE),
            (x, y + CELL_SIZE)
        ])

        # intersección real con el deck
        intersection = cell_square.intersection(deck_polygon)

        if not intersection.is_empty:

            grid_data.append({
                "id": cell_id,
                "xmin": x,
                "xmax": x + CELL_SIZE,
                "ymin": y,
                "ymax": y + CELL_SIZE,
                "area_real": intersection.area,
                "polygon": intersection
            })

            cell_id += 1

        y += CELL_SIZE
    x += CELL_SIZE


def segment_length_inside_cell(p1, p2, cell):
    x1, y1 = p1[0], p1[1]
    x2, y2 = p2[0], p2[1]

    xmin = cell["xmin"]
    xmax = cell["xmax"]
    ymin = cell["ymin"]
    ymax = cell["ymax"]

    # Parametrización del segmento
    dx = x2 - x1
    dy = y2 - y1

    t0 = 0.0
    t1 = 1.0

    for edge in [
        (-dx, x1 - xmin),
        ( dx, xmax - x1),
        (-dy, y1 - ymin),
        ( dy, ymax - y1)
    ]:
        p, q = edge

        if p == 0:
            if q < 0:
                return 0.0
        else:
            t = q / p
            if p < 0:
                if t > t1:
                    return 0.0
                if t > t0:
                    t0 = t
            else:
                if t < t0:
                    return 0.0
                if t < t1:
                    t1 = t

    if t1 < t0:
        return 0.0

    xi1 = x1 + t0 * dx
    yi1 = y1 + t0 * dy
    xi2 = x1 + t1 * dx
    yi2 = y1 + t1 * dy

    return np.sqrt((xi2 - xi1)**2 + (yi2 - yi1)**2)

# =========================
# MATRIZ DE DAÑO
# =========================
results = []

for cell in grid_data:

    crack_length = 0.0
    deep_volume = 0.0

    # ----- GRIETAS -----
    for verts_crack in crack_shapes:

        for i in range(len(verts_crack)-1):

            p1 = verts_crack[i]
            p2 = verts_crack[i+1]

            length_inside = segment_length_inside_cell(p1, p2, cell)

            if length_inside > 0:
                crack_length += length_inside

    # ----- DEFECTO PROFUNDO -----

    cell_poly = cell["polygon"]

    for p in voxel_centers:

        vx_min = p[0] - VOXEL_SIZE / 2
        vx_max = p[0] + VOXEL_SIZE / 2
        vy_min = p[1] - VOXEL_SIZE / 2
        vy_max = p[1] + VOXEL_SIZE / 2

        # 🔴 FILTRO RÁPIDO (AQUÍ VA TU IF)
        if (
            vx_max < cell["xmin"] or
            vx_min > cell["xmax"] or
            vy_max < cell["ymin"] or
            vy_min > cell["ymax"]
        ):
            continue  # no se tocan → saltar

        # Construir polígono del voxel SOLO si puede intersectar
        voxel_poly = Polygon([
            (vx_min, vy_min),
            (vx_max, vy_min),
            (vx_max, vy_max),
            (vx_min, vy_max)
        ])

        intersection = voxel_poly.intersection(cell_poly)

        if not intersection.is_empty:

            area_fraction = intersection.area / (VOXEL_SIZE**2)

            deep_volume += (VOXEL_SIZE**3) * area_fraction

   
    cell_volume = cell["area_real"] * deck_thickness
    volume_ratio = deep_volume / cell_volume if cell_volume > 0 else 0
    volume_ratio = min(volume_ratio, 1.0)

    results.append([
        cell["id"],
        crack_length,
        deep_volume,
        volume_ratio
    ])


# =========================
# EXPORTAR CSV
# =========================

df = pd.DataFrame(results, columns=[
    "Cell_ID",
    "Crack_Length_m",
    "Deep_Volume_m3",
    "Volume_Ratio"
])

df.to_csv(CSV_OUTPUT, index=False)
print("Matriz exportada:", CSV_OUTPUT)

# =========================
# VISUALIZACIÓN
# =========================

# añadir área real al dataframe
df["Area_Real_m2"] = [cell["area_real"] for cell in grid_data]

# =========================
# VALIDACIÓN GLOBAL (NUEVO)
# =========================

total_deep_volume = df["Deep_Volume_m3"].sum()
total_deck_volume = sum([c["area_real"] for c in grid_data]) * deck_thickness

print("Total volumen daño GPR:", total_deep_volume)
print("Volumen total del deck:", total_deck_volume)
print("Ratio global daño:", total_deep_volume / total_deck_volume)

# =========================
# NUEVO ÍNDICE LOCAL (AHP)
# =========================

# D_i ya es Volume_Ratio
D = df["Volume_Ratio"].values
D = np.clip(D, 0, 1)

# NUEVO: intensidad superficial efectiva de grietas
L = df["Crack_Length_m"].values / (CELL_SIZE * np.sqrt(2))
L = np.clip(L, 0, 1)

# =========================
# DEBUG / VALIDACIÓN (AÑADIR AQUÍ)
# =========================

print("\n--- DEBUG INDICE ---")

print("D stats:")
print("  min:", np.min(D))
print("  mean:", np.mean(D))
print("  max:", np.max(D))

print("L stats:")
print("  min:", np.min(L))
print("  mean:", np.mean(L))
print("  max:", np.max(L))

# Pesos obtenidos con AHP
w_D = 0.83
w_L = 0.17

values = w_D * D + w_L * L

# =========================
# DEBUG CONTRIBUCIONES (AÑADIR AQUÍ)
# =========================

contrib_D = w_D * D
contrib_L = w_L * L

print("\nContribuciones medias:")
print("  D:", np.mean(contrib_D))
print("  L:", np.mean(contrib_L))

df["Damage_Index"] = values
norm = values / (values.max() + 1e-12)
vis_norm = np.power(norm, 0.35)

global_index = np.average(
    df["Damage_Index"],
    weights=df["Area_Real_m2"]
)
print("Indice global del deck:", global_index)

timestamp = datetime.now().strftime("%Y-%m-%d_%H-%M-%S")

# =========================
# FUNCION COLOR SEGUN INDICE
# =========================

def value_to_rgb(value):
    value = np.clip(value, 0, 1)

    #fondo verde → rojo (sin azul)
    cmap = plt.cm.RdYlGn_r

    #aumentar contraste en zona alta (rojos)
    value = np.power(value, 0.25)

    #forzar mínimo para que no sea blanco
    value = 0.15 + 0.85 * value

    r, g, b, _ = cmap(value)

    return float(r), float(g), float(b)

def compute_progression_index(historical_values, current_value):

    if len(historical_values) == 0:
        return 0.0

    first_value = historical_values[0]

    #Caso especial: daño inicial cero
    if abs(first_value) < 1e-12:
        if current_value > 0:
            return 1.0   # incremento del 100%
        else:
            return 0.0   # sigue sin daño

    progression = (current_value - first_value) / first_value
    return progression

# =========================
# CREAR IFC ANALITICO
# =========================

if os.path.exists(OUTPUT_IFC):
    model = ifcopenshell.open(OUTPUT_IFC)
    print("IFC previo encontrado. Actualizando resultados...")
else:
    model = ifcopenshell.open(IFC_PATH)
    print("Creando nuevo IFC de análisis...")


owner_history = model.by_type("IfcOwnerHistory")[0]
context = model.by_type("IfcGeometricRepresentationContext")[0]
spatial = None

for cls in ["IfcBridge", "IfcBuilding", "IfcFacility"]:
    elems = model.by_type(cls)
    if elems:
        spatial = elems[0]
        break

if spatial is None:
    raise Exception("No se encontró estructura espacial válida")

existing_cells = {
    elem.Name: elem
    for elem in model.by_type("IfcBuildingElementProxy")
    if elem.Name and elem.Name.startswith("DamageCell_")
}

for idx, cell in enumerate(grid_data):

    damage_value = float(df.loc[idx, "Damage_Index"])
    cell_name = f"DamageCell_{idx}"

    # Crear o recuperar celda
    if cell_name in existing_cells:
        cell_element = existing_cells[cell_name]
        is_new_cell = False
    else:
        cell_element = model.create_entity(
            "IfcBuildingElementProxy",
            GlobalId=ifcopenshell.guid.new(),
            OwnerHistory=owner_history,
            Name=cell_name
        )
        is_new_cell = True

    # =========================
    # RECUPERAR HISTÓRICO DE ÍNDICES
    # =========================

    historical_values = []

    for rel in model.by_type("IfcRelDefinesByProperties"):
        if cell_element in rel.RelatedObjects:
            pset = rel.RelatingPropertyDefinition
            if pset and pset.Name == "Pset_DamageAnalysis":
                for prop in pset.HasProperties:
                    if prop.Name.startswith("Damage_Index_"):
                        try:
                            historical_values.append(float(prop.NominalValue.wrappedValue))
                        except:
                            pass

    # Calcular índice de progresión
    progression_index = compute_progression_index(
        historical_values,
        damage_value
    )

    # Si ya existía, no volver a crear geometría
    if cell_name in existing_cells:
        solid = cell_element.Representation.Representations[0].Items[0]
    else:


        # Geometría real recortada
        cell_square = Polygon([
            (cell["xmin"], cell["ymin"]),
            (cell["xmax"], cell["ymin"]),
            (cell["xmax"], cell["ymax"]),
            (cell["xmin"], cell["ymax"])
        ])

        intersection = cell_square.intersection(deck_polygon)

        if intersection.is_empty:
            continue

        coords = list(intersection.exterior.coords)
        Z_OFFSET = 0.02
        points_ifc = []

        for x_pt, y_pt in coords:
            pt = model.create_entity(
                "IfcCartesianPoint",
                Coordinates=[float(x_pt), float(y_pt), float(zmin + Z_OFFSET)]
            )
            points_ifc.append(pt)

        polyline = model.create_entity(
            "IfcPolyline",
            Points=points_ifc
        )


        profile = model.create_entity(
            "IfcArbitraryClosedProfileDef",
            ProfileType="AREA",
            OuterCurve=polyline
        )

        direction = model.create_entity("IfcDirection", DirectionRatios=(0.0, 0.0, 1.0))

        placement = model.create_entity(
            "IfcAxis2Placement3D",
            Location=model.create_entity("IfcCartesianPoint", Coordinates=[0.0, 0.0, 0.0])
        )

        solid = model.create_entity(
            "IfcExtrudedAreaSolid",
            SweptArea=profile,
            ExtrudedDirection=direction,
            Depth=float(deck_thickness),
            Position=placement
        )

        shape_rep = model.create_entity(
            "IfcShapeRepresentation",
            ContextOfItems=context,
            RepresentationIdentifier="Body",
            RepresentationType="SweptSolid",
            Items=[solid]
        )

        product_shape = model.create_entity(
            "IfcProductDefinitionShape",
            Representations=[shape_rep]
        )

        cell_element.Representation = product_shape

        # Containment SOLO si es nueva
        if is_new_cell:
            model.create_entity(
                "IfcRelContainedInSpatialStructure",
                GlobalId=ifcopenshell.guid.new(),
                OwnerHistory=owner_history,
                RelatedElements=[cell_element],
                RelatingStructure=spatial
            )
                

    # Buscar si ya existe Pset_DamageAnalysis
    existing_pset = None

    for rel in model.by_type("IfcRelDefinesByProperties"):
        if cell_element in rel.RelatedObjects:
            pset_candidate = rel.RelatingPropertyDefinition
            if pset_candidate and pset_candidate.Name == "Pset_DamageAnalysis":
                existing_pset = pset_candidate
                break

    prop = model.create_entity(
        "IfcPropertySingleValue",
        Name=f"Damage_Index_{timestamp}",
        NominalValue=model.create_entity("IfcReal", damage_value)
    )

    prop_progression = model.create_entity(
        "IfcPropertySingleValue",
        Name=f"Damage_Progression_{timestamp}",
        NominalValue=model.create_entity("IfcReal", progression_index)
    )

    if existing_pset:

        current_props = list(existing_pset.HasProperties)
        current_props.append(prop)
        current_props.append(prop_progression)
        existing_pset.HasProperties = current_props

    else:

        pset = model.create_entity(
            "IfcPropertySet",
            GlobalId=ifcopenshell.guid.new(),
            OwnerHistory=owner_history,
            Name="Pset_DamageAnalysis",
            HasProperties=[prop, prop_progression]
        )

        model.create_entity(
            "IfcRelDefinesByProperties",
            GlobalId=ifcopenshell.guid.new(),
            OwnerHistory=owner_history,
            RelatedObjects=[cell_element],
            RelatingPropertyDefinition=pset
        )


    display_value = norm[idx]
    r, g, b = value_to_rgb(display_value)

    # Buscar StyledItem existente
    existing_styled = None

    for styled_item in model.by_type("IfcStyledItem"):
        if styled_item.Item == solid:
            existing_styled = styled_item
            break

    if existing_styled:
        # Actualizar color existente
        surface_style = existing_styled.Styles[0]
        rendering = surface_style.Styles[0]
        colour = rendering.SurfaceColour

        colour.Red = r
        colour.Green = g
        colour.Blue = b

    else:
        # Crear solo si no existe
        colour = model.create_entity(
            "IfcColourRgb",
            Name=None,
            Red=r,
            Green=g,
            Blue=b
        )

        rendering = model.create_entity(
            "IfcSurfaceStyleRendering",
            SurfaceColour=colour,
            Transparency=0.0
        )

        surface_style = model.create_entity(
            "IfcSurfaceStyle",
            Name=f"DamageStyle_{idx}",
            Side="BOTH",
            Styles=[rendering]
        )

        model.create_entity(
            "IfcStyledItem",
            Item=solid,
            Styles=[surface_style]
        )



model.write(OUTPUT_IFC)
print("IFC analitico generado correctamente.")

# =========================
# MATRIZ 2D ESTRUCTURADA
# =========================

nx = int(np.ceil((xmax - xmin) / CELL_SIZE))
ny = int(np.ceil((ymax - ymin) / CELL_SIZE))

matrix_2d = np.zeros((nx, ny))

for idx, cell in enumerate(grid_data):
    ix = int((cell["xmin"] - xmin) / CELL_SIZE)
    iy = int((cell["ymin"] - ymin) / CELL_SIZE)
    matrix_2d[ix, iy] = df.loc[idx, "Damage_Index"]

# Exportar matriz 2D
matrix_df = pd.DataFrame(matrix_2d)
matrix_df.to_csv("matriz_2D_estructurada.csv", index=False)

# Exportar índice global
global_df = pd.DataFrame({
    "Indice_Global_Deck": [global_index]
})
global_df.to_csv("indice_global.csv", index=False)

fig, ax = plt.subplots()

for i, cell in enumerate(grid_data):

    cell_square = Polygon([
        (cell["xmin"], cell["ymin"]),
        (cell["xmax"], cell["ymin"]),
        (cell["xmax"], cell["ymax"]),
        (cell["xmin"], cell["ymax"])
    ])

    intersection = cell_square.intersection(deck_polygon)

    if not intersection.is_empty:

        x_int, y_int = intersection.exterior.xy
        ax.fill(
            x_int,
            y_int,
            color=plt.cm.RdYlGn_r(vis_norm[i])
        )

ax.set_xlim(xmin, xmax)
ax.set_ylim(ymin, ymax)
ax.set_aspect("equal")
plt.title("Combined Potential Damage Index Map")
plt.show()
