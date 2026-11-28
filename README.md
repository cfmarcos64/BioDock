# 🧬 BioDock Studio

**BioDock Studio** es una aplicación web interactiva desarrollada en **Streamlit** para la inspección estructural de proteínas, preparación de complejos macromoleculares para **acoplamiento molecular (AutoDock Vina)**, generación de flujos automatizados de **dinámica molecular (GROMACS y OpenMM)** en entornos **HPC (SLURM)** y análisis estadístico/gráfico de trayectorias.

---

## ✨ Características Principales

La aplicación organiza el flujo completo de bioinformática estructural en **7 pestañas modulares**:

1. **👁️ Visor 3D & Preparación**
   * Descarga directa de estructuras desde **RCSB PDB** por código de 4 letras o carga de archivos `.pdb` locales.
   * Generador de archivos de entrada y scripts **SLURM** a partir de secuencia primaria para predicción y relajación estructural en HPC (**Boltz-1**, **AlphaFold2** y **Rosetta**).
   * Limpieza interactiva de cadenas, moléculas de agua (`HOH`), iones y selección granular de cofactores/heterogénos retenidos.
   * Visualización 3D interactiva (`py3Dmol` / `stmol`) con estilos *Cartoon*, *Surface*, *Sticks*, coloreado por estructura secundaria, factor B o propiedades fisicoquímicas, detección de bolsillo catalítico y análisis de interacciones no covalentes mediante **PLIP** (con diagrama 2D vectorial `.svg` estilo LigPlot y exportación de scripts `.pml` / sesiones `.pse` para **PyMOL**).

2. **📊 Propiedades Fisicoquímicas & Secuencia**
   * Extracción automática de metadatos cristalográficos/RCSB (método experimental, resolución, organismo, sistema de expresión, mutaciones y detección heurística de proteínas de membrana).
   * Cálculo de peso molecular ($\text{kDa}$), punto isoeléctrico ($\text{pI}$), índice de inestabilidad, aromaticidad y porcentaje de estructura secundaria ($\alpha$-hélice / lámina $\beta$), con exportación a `.fasta`.

3. **🧪 Preparación Docking (Vina)**
   * **Receptor:** Protonación dependiente del pH mediante **PDB2PQR + PROPKA** (o respaldo rápido con Open Babel), asignación de cargas parciales Gasteiger y exportación a `.pdbqt` rígido.
   * **Ligando:** Preparación de ligandos cristalográficos (con recuperación automática de SMILES desde RCSB para asignar órdenes de enlace mediante RDKit) o ligandos externos en lote (`.sdf`, `.mol2`, `.pdb`, `.smi`) con generación de confórmeros 3D (`ETKDGv3` + `MMFF94`) y exportación a `.pdbqt` vía **Meeko** / Open Babel.
   * **Caja de Docking:** Definición interactiva en 3D (centrada en ligando o docking ciego), cálculo de volumen, generación del archivo de configuración de **AutoDock Vina** y script **SLURM** con uso de almacenamiento temporal `scratch`.

4. **📈 Resultados de Docking**
   * Lectura de poses multi-modelo (`.pdbqt`, `.sdf`, `.pdb`), estimación de constante de inhibición ($K_i = e^{\Delta G / RT}$ a $298.15\text{ K}$) y cálculo de **RMSD** con simetría molecular frente al ligando cristalográfico de referencia.
   * Inspección 3D de interacciones por pose, mapas 2D `.svg`, matriz comparativa residuo $\times$ pose y exportación a PyMOL.

5. **🧬 GROMACS (Dinámica Molecular)**
   * Preparación de sistemas *apo* o complejos proteína-ligando (a partir de poses cristalográficas o resultados externos del HPC, conservando órdenes de enlace y estados de protonación).
   * Renombrado automático de estados de protonación (`HID`, `HIE`, `HIP`, `ASH`, `GLH`, `LYN`, `CYX`) compatible con campos de fuerza **AMBER** (`amber99sb-ildn`, `amber03`, etc.).
   * Exportación de paquete `.zip` reanudable con archivos `.mdp` (`ions`, `em`, `nvt`, `npt`, `md`), script de ensamblaje (`prepare_system.py`) y lanzador `run_gromacs.sh` para **SLURM** con parametrización automática del ligando vía **ACPYPE** (`GAFF2` + cargas `AM1-BCC`) y post-procesado automático (`PBC`, trayectoria ligera sin agua `md_dry` para PyMOL y métricas `.xvg`).

6. **⚡ OpenMM (Dinámica Molecular en GPU)**
   * Generación de paquetes listos para ejecutar en GPU (`CUDA` / `OpenCL`) mediante `run_openmm.py` y `run_openmm.sh` (SLURM).
   * Parametrización automática de proteínas con campos de fuerza AMBER y ligandos pequeños con **OpenFF 2.1.0 (Sage)** vía `openmmforcefields`, incluyendo baróstato Monte Carlo, equilibración NPT y reporte de trayectoria.

7. **📉 Análisis GROMACS (`.xvg`)**
   * Cargador múltiple de archivos `.xvg` (`rmsd_protein.xvg`, `rmsd_ligand.xvg`, `rmsf.xvg`, `gyrate.xvg`, `hbond.xvg`, energía, temperatura, etc.) con lectura automática de cabeceras y leyendas de GROMACS/Grace.
   * Cálculo estadístico en ventana estacionaria configurable ($\text{media} \pm \text{SD}$, mínimo y máximo), suavizado mediante media móvil, exportación de resumen a `.csv` y generación de gráficas de alta resolución (`.png` a 300 DPI y `.svg` vectorial).

---

## 🛠️ Requisitos e Instalación Local

### 1. Dependencias del sistema (Linux / WSL / macOS)
Se recomienda instalar Open Babel a nivel de sistema o mediante Conda:

```bash
sudo apt-get update && sudo apt-get install -y openbabel libopenbabel-dev libxrender1 libxext6
```

### 2. Entorno Python (Conda o venv)

```bash
git clone https://github.com/tu-usuario/biodock-studio.git
cd biodock-studio

conda create -n biodock python=3.11 -y
conda activate biodock
pip install -r requirements.txt
```

### 3. Ejecutar la aplicación

```bash
streamlit run Docking_prep.py
```

---

## ☁️ Despliegue en Streamlit Community Cloud

El repositorio incluye los archivos necesarios para desplegarse directamente en **Streamlit Cloud**:
* `Docking_prep.py`: Script principal de la aplicación.
* `requirements.txt`: Dependencias de Python (`streamlit`, `biopython`, `py3Dmol`, `stmol`, `rdkit`, `openbabel-wheel`, `meeko`, `pdb2pqr`, `plip`, `matplotlib`, `numpy`, `pandas`, `scipy`).
* `packages.txt`: Paquetes de sistema Debian/Ubuntu (`openbabel`, `libopenbabel-dev`, `libxrender1`, `libxext6`).

> **Nota sobre ejecución híbrida (Web + HPC):** Las tareas intensivas de cómputo (predicción estructural con Boltz-1/AlphaFold2, docking con AutoDock Vina y simulaciones de dinámica molecular con GROMACS/OpenMM) están diseñadas para delegarse a un clúster **SLURM** mediante los paquetes `.zip` y scripts `.sh` generados por la aplicación, analizando posteriormente los resultados de vuelta en las pestañas 4 y 7.

---

## 📄 Autoría y Licencia

Desarrollado por **Carlos Fernández**.  
Uso académico y de investigación en bioinformática estructural y diseño de fármacos asistido por ordenador.