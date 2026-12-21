# -*- coding: utf-8 -*-
"""Traducciones al ingles de la interfaz de BioDock Studio.

La clave de cada entrada es el texto original en espanol, tal y como aparece
en Docking_prep.py dentro de la funcion t(). Si una clave no esta aqui, t()
devuelve el texto en espanol, asi que la app nunca se rompe por una
traduccion que falte.

Para anadir otro idioma: copia este archivo, traduce los valores y amplia
LANGUAGES y t() en la seccion 0.1b de Docking_prep.py.
"""

EN = {
    '  · 🟢 cristalográfico':
        '  · 🟢 crystallographic',
    '  · 🟣 pose':
        '  · 🟣 pose',
    ' ({0} residuos)':
        ' ({0} residues)',
    ' y ':
        ' and ',
    '### ⚙️ Panel de Limpieza: `{0}`':
        '### ⚙️ Cleaning panel: `{0}`',
    '### ⚡ Entrada para OpenMM (Dinámica Molecular en GPU)':
        '### ⚡ OpenMM input (GPU molecular dynamics)',
    '### 👁️ Visor 3D Interactivo':
        '### 👁️ Interactive 3D viewer',
    '### 📈 Análisis de resultados de docking':
        '### 📈 Docking results analysis',
    '### 📉 Visor y Analizador de Trayectorias GROMACS / OpenMM (`.xvg`)':
        '### 📉 GROMACS / OpenMM trajectory viewer and analyser (`.xvg`)',
    '### 📊 Propiedades Fisicoquímicas, Metadatos RCSB y Secuencia':
        '### 📊 Physicochemical properties, RCSB metadata and sequence',
    '### 🛡️ Auditor de Confianza y Afinidad IA (Boltz-2 / AlphaFold 3)':
        '### 🛡️ AI confidence and affinity auditor (Boltz-2 / AlphaFold 3)',
    '### 🧪 Preparación para AutoDock Vina':
        '### 🧪 AutoDock Vina preparation',
    '### 🧬 Entrada para GROMACS (dinámica molecular)':
        '### 🧬 GROMACS input (molecular dynamics)',
    '### 🧬 Generador Multi-Entidad para Superordenador (HPC / Colab)':
        '### 🧬 Multi-entity generator for HPC / Colab',
    '#### 1. Cadenas proteicas':
        '#### 1. Protein chains',
    '#### 2. Ligandos pequeños opcionales (Boltz-2)':
        '#### 2. Optional small ligands (Boltz-2)',
    '#### 3. Configuración del trabajo en el clúster (SLURM)':
        '#### 3. Cluster job settings (SLURM)',
    '#### Cofactores / iones retenidos (parametrización .itp / HPC)':
        '#### Retained cofactors / ions (.itp / HPC parameterisation)',
    '#### Parámetros':
        '#### Parameters',
    '#### Parámetros de la simulación':
        '#### Simulation parameters',
    '#### 🏛️ Información Cristalográfica / RCSB PDB':
        '#### 🏛️ Crystallographic information / RCSB PDB',
    '#### 👁️ Mapa 3D de Confianza (Escala AlphaFold / Boltz)':
        '#### 👁️ 3D confidence map (AlphaFold / Boltz scale)',
    '#### 💊 Ligando → SDF / PDBQT':
        '#### 💊 Ligand → SDF / PDBQT',
    '#### 💾 Exportación y Paso a Docking':
        '#### 💾 Export and hand-off to docking',
    '#### 📈 Gráficas interactivas y exportación para publicación':
        '#### 📈 Interactive plots and publication-ready export',
    '#### 📊 Indicadores de Calidad Estructural':
        '#### 📊 Structural quality indicators',
    '#### 📊 Resumen estadístico (fase estacionaria)':
        '#### 📊 Statistical summary (steady-state phase)',
    '#### 📥 Cargar o cambiar estructura proteica':
        '#### 📥 Load or change protein structure',
    '#### 📦 Archivos listos para descargar y ejecutar en HPC o Colab:':
        '#### 📦 Files ready to download and run on HPC or Colab:',
    '#### 📦 Caja de docking':
        '#### 📦 Docking box',
    '#### 🚀 Continuar flujo en BioDock Studio':
        '#### 🚀 Continue the workflow in BioDock Studio',
    '#### 🧪 Predicción de Afinidad de Unión (Boltz-2)':
        '#### 🧪 Binding affinity prediction (Boltz-2)',
    '#### 🧬 Receptor → PDBQT':
        '#### 🧬 Receptor → PDBQT',
    '##### 1. Boltz-2 (Formato YAML multi-entidad + Script SLURM)':
        '##### 1. Boltz-2 (multi-entity YAML + SLURM script)',
    '##### 2. AlphaFold2 (FASTA + Script SLURM · modo `{0}`)':
        '##### 2. AlphaFold2 (FASTA + SLURM script · `{0}` mode)',
    '##### 3. Rosetta (Flags para Modelado/Relajación + SLURM)':
        '##### 3. Rosetta (modelling/relaxation flags + SLURM)',
    '##### ⚙️ Modo de cálculo y generación de paquete (PC local + SLURM)':
        '##### ⚙️ Calculation mode and package generation (local PC + SLURM)',
    '##### 🚀 Cribado Virtual Masivo en HPC / PC local ({0} ligandos preparados)':
        '##### 🚀 High-throughput virtual screening on HPC / local PC ({0} prepared ligands)',
    '% Hélice α':
        '% α-helix',
    '% Lámina β':
        '% β-sheet',
    '**Archivos incluidos en el `.zip`:**\n* `{0}_receptor.pdbqt` (receptor preparado)\n* `ligands/*.pdbqt` ({1} ligandos) y `ligands_list.txt`\n* `vina_config.txt` (coordenadas de la caja y parámetros)\n* `{2}` (cuaderno listo para **Google Colab**)\n* `run_vina.py` (ejecución en **PC local** y resumen de resultados)\n* `run_vina_hpc.sh` (**Job Array SLURM** para clúster HPC)\n\n#### 1. Ejecución en Google Colab (sin instalar Vina ni usar HPC)\nExtrae `{3}` y súbelo a [Google Colab](https://colab.research.google.com/). Sube también el `.zip` completo al panel lateral de archivos de Colab y pulsa **Ejecutar todas** (`Ctrl+F9`). Al terminar se descargará `{4}_screening_results.zip` con `ranking_vina.csv` y todos los `_out.pdbqt`.\n\n#### 2. Ejecución en PC local (Windows / Linux / macOS)\nDescomprime el ZIP y ejecuta en esa carpeta (si estás en Windows, asegúrate de tener `vina` en el PATH o coloca `vina_1.2.7_win.exe` dentro de la misma carpeta):\n```bash\npython run_vina.py\n```\n\n#### 3. Ejecución en clúster HPC (SLURM Job Array)\nSube los archivos descomprimidos al clúster y envía el array de tareas:\n```bash\nmkdir -p logs results\nsbatch run_vina_hpc.sh\n```':
        '**Files included in the `.zip`:**\n* `{0}_receptor.pdbqt` (prepared receptor)\n* `ligands/*.pdbqt` ({1} ligands) and `ligands_list.txt`\n* `vina_config.txt` (box coordinates and parameters)\n* `{2}` (notebook ready for **Google Colab**)\n* `run_vina.py` (run on a **local PC** and summarise results)\n* `run_vina_hpc.sh` (**SLURM job array** for an HPC cluster)\n\n#### 1. Running on Google Colab (no Vina install, no HPC)\nExtract `{3}` and upload it to [Google Colab](https://colab.research.google.com/). Upload the full `.zip` to the Colab file panel as well and press **Run all** (`Ctrl+F9`). When it finishes, `{4}_screening_results.zip` is downloaded with `ranking_vina.csv` and all the `_out.pdbqt` files.\n\n#### 2. Running on a local PC (Windows / Linux / macOS)\nUnzip the package and run this in that folder (on Windows, make sure `vina` is on the PATH or place `vina_1.2.7_win.exe` in the same folder):\n```bash\npython run_vina.py\n```\n\n#### 3. Running on an HPC cluster (SLURM job array)\nUpload the unzipped files to the cluster and submit the job array:\n```bash\nmkdir -p logs results\nsbatch run_vina_hpc.sh\n```',
    '**Archivos incluidos en el `.zip`:**\n{0}\n\n#### 1. Ejecución en Google Colab (sin instalar Vina)\nExtrae `{1}` y súbelo a [Google Colab](https://colab.research.google.com/). Sube también el archivo `.zip` completo al panel de archivos de Colab y pulsa **Ejecutar todas**.\n\n#### 2. Ejecución en PC local\nDescomprime el ZIP y ejecuta en esa carpeta (si estás en Windows, asegúrate de tener `vina` en el PATH o coloca `vina_1.2.7_win.exe` dentro de la misma carpeta):\n```bash\npython run_vina.py\n```\n\n#### 3. Ejecución en clúster HPC (SLURM)\nSube los archivos descomprimidos al clúster y envía el trabajo a la cola:\n```bash\nsbatch {2}\n```':
        '**Files included in the `.zip`:**\n{0}\n\n#### 1. Running on Google Colab (no Vina install)\nExtract `{1}` and upload it to [Google Colab](https://colab.research.google.com/). Upload the full `.zip` to the Colab file panel as well and press **Run all**.\n\n#### 2. Running on a local PC\nUnzip the package and run this in that folder (on Windows, make sure `vina` is on the PATH or place `vina_1.2.7_win.exe` in the same folder):\n```bash\npython run_vina.py\n```\n\n#### 3. Running on an HPC cluster (SLURM)\nUpload the unzipped files to the cluster and submit the job:\n```bash\nsbatch {2}\n```',
    '**Centro (Å)**':
        '**Centre (Å)**',
    '**Clasificación:** `{0}`':
        '**Classification:** `{0}`',
    '**Interacciones detectadas**':
        '**Detected interactions**',
    '**Interacciones por pose**':
        '**Interactions per pose**',
    '**Mutaciones reportadas:** `{0}`':
        '**Reported mutations:** `{0}`',
    '**Método de determinación:** `{0}`':
        '**Experimental method:** `{0}`',
    '**Opciones de Filtrado & Limpieza** (se aplican al instante)':
        '**Filtering & cleaning options** (applied instantly)',
    '**Organismo:** `{0}`':
        '**Organism:** `{0}`',
    '**RMSD l.b. / u.b. (vs pose 1)**: distancia entre cada pose y la mejor pose del archivo (no frente al cristal): u.b. empareja cada átomo con su homólogo; l.b. con el átomo más cercano del mismo elemento (l.b. ≤ u.b.). **Ki estimada** = exp(ΔG/RT), T = 298,15 K (orientativa). **Nº conf. en clúster / Runs totales**: solo en resultados generados con el modo «Runs independientes».':
        '**RMSD l.b. / u.b. (vs pose 1)**: distance between each pose and the best pose in the file (not against the crystal structure): u.b. matches every atom with its counterpart; l.b. with the nearest atom of the same element (l.b. ≤ u.b.). **Estimated Ki** = exp(ΔG/RT), T = 298.15 K (indicative). **No. conf. in cluster / Total runs**: only for results produced with the «independent runs» mode.',
    '**Residuos × poses** (HB puente H · HP hidrofóbico · SB puente salino · πS apilamiento π · πC π–catión · HX halógeno · WB agua · MC metal; `~` = aproximado)':
        '**Residues × poses** (HB H-bond · HP hydrophobic · SB salt bridge · πS π-stacking · πC π-cation · HX halogen · WB water · MC metal; `~` = approximate)',
    '**Resolución:** `{0}`':
        '**Resolution:** `{0}`',
    '**Resumen Activo:**':
        '**Active summary:**',
    '**Secuencia primaria — cadena {0}** (H = hélice, E = lámina)':
        '**Primary sequence — chain {0}** (H = helix, E = sheet)',
    '**Sistema de expresión:** `{0}`':
        '**Expression system:** `{0}`',
    '**Tamaño (Å)**':
        '**Size (Å)**',
    '. El ZIP incluirá los scripts y la configuración, pero prepáralos arriba si quieres que vayan ya empaquetados.':
        '. The ZIP will include the scripts and the configuration, but prepare them above if you want them packaged too.',
    '1. Estructura predicha (.cif / .pdb):':
        '1. Predicted structure (.cif / .pdb):',
    '2 fs con restricciones h-bonds es lo estándar. 4 fs exige masas de H aumentadas.':
        '2 fs with h-bond constraints is the standard. 4 fs requires hydrogen mass repartitioning.',
    '2. Confianza (confidence_*.json, opcional):':
        '2. Confidence (confidence_*.json, optional):',
    '3. Afinidad (affinity_*.json, opcional):':
        '3. Affinity (affinity_*.json, optional):',
    'AM1-BCC (recomendado, más lento)':
        'AM1-BCC (recommended, slower)',
    'Activa arriba «Mostrar interacciones ligando–proteína» para exportar el script con interacciones a ChimeraX.':
        'Enable «Show ligand–protein interactions» above to export the interaction script to ChimeraX.',
    'Activa arriba «Mostrar interacciones ligando–proteína» para generar la sesión de PyMOL.':
        'Enable «Show ligand–protein interactions» above to generate the PyMOL session.',
    'Afinidad (kcal/mol)':
        'Affinity (kcal/mol)',
    'Agua':
        'Water',
    'Analizando poses...':
        'Analysing poses...',
    'Analizar poses':
        'Analyse poses',
    'Apilamiento π':
        'π-stacking',
    'Archivo':
        'File',
    'Archivo PDB limpio de entrada':
        'Clean input PDB file',
    'Archivo externo (SDF, MOL2, PDB, SMI)':
        'External file (SDF, MOL2, PDB, SMI)',
    'Arcoíris (N→C)':
        'Rainbow (N→C)',
    'Aromaticidad':
        'Aromaticity',
    'Asignar nombre convencional a `{0}`:':
        'Assign a conventional name to `{0}`:',
    'Auditor de Confianza IA (Boltz-2 / AlphaFold 3)':
        'AI Confidence Auditor (Boltz-2 / AlphaFold 3)',
    'Añade hidrógenos según el pH, calcula cargas parciales (Gasteiger) y exporta SDF / PDBQT. Las aguas se eliminan siempre en esta etapa.':
        'Adds hydrogens according to pH, computes partial charges (Gasteiger) and exports SDF / PDBQT. Water molecules are always removed at this stage.',
    'Baja':
        'Low',
    'BioDock_Studio_Guia_Usuario.html':
        'BioDock_Studio_User_Guide.html',
    'Blanco':
        'White',
    'Bolas y palos':
        'Ball and stick',
    'Buscar en RCSB':
        'Search RCSB',
    'Básico (+)':
        'Basic (+)',
    'Cadena':
        'Chain',
    'Cadenas a conservar:':
        'Chains to keep:',
    'Caja':
        'Box',
    'Caja centrada en el ligando cristalográfico elegido (sitio activo conocido). Ajusta margen, centro y tamaño; el visor se actualiza al instante.':
        'Box centred on the selected crystallographic ligand (known active site). Adjust the margin, centre and size; the viewer updates instantly.',
    'Campo de fuerzas':
        'Force field',
    'Campo de fuerzas (proteína)':
        'Force field (protein)',
    'Campo de fuerzas del ligando':
        'Ligand force field',
    'Carga formal':
        'Formal charge',
    'Carga las poses (Vina `.pdbqt`, SDF o PDB multimodelo) y analiza sus interacciones con el receptor: visor 3D, mapa 2D y resumen de todas las poses.':
        'Load the poses (Vina `.pdbqt`, SDF or multi-model PDB) and analyse their interactions with the receptor: 3D viewer, 2D map and a summary of all poses.',
    'Carga neta':
        'Net charge',
    'Carga neta formal':
        'Formal net charge',
    'Cargas':
        'Charges',
    'Cargas del ligando':
        'Ligand charges',
    'Cartoon (flechas)':
        'Cartoon (arrows)',
    'Cartoon ovalado':
        'Oval cartoon',
    'Centrar la caja en:':
        'Centre the box on:',
    'ChimeraX (.cxc)':
        'ChimeraX (.cxc)',
    'Cian':
        'Cyan',
    'Clasificación':
        'Classification',
    'Cofactor / ligando orgánico (HPC / ACPYPE)':
        'Cofactor / organic ligand (HPC / ACPYPE)',
    'Color:':
        'Colour:',
    'Comandos de entorno / módulos en el HPC:':
        'Environment / module commands on the HPC:',
    'Complejo con el ligando cristalográfico preparado':
        'Complex with the prepared crystallographic ligand',
    'Complejo con pose externa / docking del HPC':
        'Complex with external pose / HPC docking',
    'Complejo con pose externa / resultados del docking':
        'Complex with external pose / docking results',
    'Conc. NaCl (M)':
        'NaCl conc. (M)',
    'Confiable':
        'Confident',
    'Configura complejos monoméricos, homodímeros, complejos proteína–proteína o proteína–ligando para **Boltz-2**, **AlphaFold2** y **Rosetta**.':
        'Set up monomers, homodimers, protein–protein or protein–ligand complexes for **Boltz-2**, **AlphaFold2** and **Rosetta**.',
    'Contacto hidrofóbico':
        'Hydrophobic contact',
    'Contacto hidrofóbico (aprox.)':
        'Hydrophobic contact (approx.)',
    'Contacto polar (aprox.)':
        'Polar contact (approx.)',
    'Contorno':
        'Outline',
    'Conversión oficial de Boltz-2: ΔG ≈ (6 − affinity_pred_value) × 1.364 kcal/mol. Para discriminar análogos muy cercanos, contrasta con AutoDock Vina (Pestaña 3/4) o dinámica molecular.':
        'Official Boltz-2 conversion: ΔG ≈ (6 − affinity_pred_value) × 1.364 kcal/mol. To discriminate between very close analogues, cross-check with AutoDock Vina (tabs 3/4) or molecular dynamics.',
    'Coordinación metálica':
        'Metal coordination',
    'Código (máx. 3 letras):':
        'Code (max. 3 letters):',
    'Código PDB (Ej. 1HSG, 4AKE)':
        'PDB code (e.g. 1HSG, 4AKE)',
    'Código PDB:':
        'PDB code:',
    'Cúbica':
        'Cubic',
    'Descarga una guía rápida con las funciones y flujos de trabajo de las 7 pestañas.':
        'Download a quick guide to the features and workflows of the 7 tabs.',
    'Detalle técnico de conexión: {0}':
        'Connection details: {0}',
    'Dibuja una línea blanca alrededor de las formas: separa las zonas que se solapan y da relieve a la estructura.':
        'Draws a white outline around the shapes: it separates overlapping regions and adds depth to the structure.',
    'Distancia (Å)':
        'Distance (Å)',
    'Distancia al borde (nm)':
        'Distance to the edge (nm)',
    'Distancia soluto–borde (nm)':
        'Solute–edge distance (nm)',
    'Distribución pLDDT proteína':
        'Protein pLDDT distribution',
    'Docking completo (búsqueda conformacional global)':
        'Full docking (global conformational search)',
    'Dodecaedro rómbico (menos agua)':
        'Rhombic dodecahedron (less water)',
    'Déjalo en blanco para usar la cola por defecto del clúster.':
        "Leave it blank to use the cluster's default queue.",
    'Déjalo en blanco para usar la partición por defecto de tu clúster.':
        "Leave it blank to use your cluster's default partition.",
    'Ejecutable de PyMOL: {0}':
        'PyMOL executable: {0}',
    'El archivo subido no contiene registros ATOM/HETATM válidos.':
        'The uploaded file contains no valid ATOM/HETATM records.',
    'El ejecutable de PyMOL no generó el .pse.':
        'The PyMOL executable did not produce the .pse file.',
    'El estándar PDB admite como máximo 3 caracteres en el nombre del residuo.':
        'The PDB standard allows at most 3 characters in a residue name.',
    'El ligando es más largo que la dimensión menor de la caja: puede no caber en algunas orientaciones. Agranda la caja.':
        'The ligand is longer than the smallest box dimension: it may not fit in some orientations. Enlarge the box.',
    'El ligando no traía hidrógenos: se añadieron sin considerar el pH. Revisa su estado de protonación (el PDBQT de Vina no incluye los H apolares).':
        'The ligand had no hydrogens: they were added without considering pH. Check its protonation state (Vina PDBQT files do not include non-polar hydrogens).',
    'El receptor debe estar en el mismo sistema de coordenadas que usaste en el docking.':
        'The receptor must be in the same coordinate frame you used for docking.',
    'Eliminar iones y sales (Na, Cl, Mg...)':
        'Remove ions and salts (Na, Cl, Mg...)',
    'Eliminar moléculas de agua (HOH)':
        'Remove water molecules (HOH)',
    'Enlace de halógeno':
        'Halogen bond',
    'Epsilon (kJ/mol)':
        'Epsilon (kJ/mol)',
    'Error al descargar el PDB.':
        'Error downloading the PDB file.',
    'Error al leer `{0}`: {1}':
        'Error reading `{0}`: {1}',
    'Escribir otro...':
        'Type another...',
    'Esferas (van der Waals)':
        'Spheres (van der Waals)',
    'Esqueleto (Backbone)':
        'Backbone',
    'Esta pestaña necesita Open Babel (`pip install openbabel-wheel`).':
        'This tab needs Open Babel (`pip install openbabel-wheel`).',
    'Esta pestaña necesita Open Babel y RDKit: `pip install openbabel-wheel rdkit` (y `meeko gemmi` para leer bien los PDBQT de Vina).':
        'This tab needs Open Babel and RDKit: `pip install openbabel-wheel rdkit` (plus `meeko gemmi` to read Vina PDBQT files properly).',
    'Esta pestaña necesita Open Babel y RDKit: `pip install openbabel-wheel rdkit`.':
        'This tab needs Open Babel and RDKit: `pip install openbabel-wheel rdkit`.',
    'Estado':
        'Status',
    'Estados de protonación respetados: ':
        'Protonation states preserved: ',
    'Estilo:':
        'Style:',
    'Estructura secundaria':
        'Secondary structure',
    'Estructura secundaria: {0}':
        'Secondary structure: {0}',
    'Etiquetas de residuos':
        'Residue labels',
    'Exhaustiveness (Batch):':
        'Exhaustiveness (batch):',
    'Exhaustiveness:':
        'Exhaustiveness:',
    'Factor B':
        'B-factor',
    'Fallo al ejecutar PyMOL: {0}':
        'PyMOL failed to run: {0}',
    'Familia AMBER: es la compatible con GAFF/GAFF2 para el ligando.':
        'AMBER family: the one compatible with GAFF/GAFF2 for the ligand.',
    'Fase estacionaria (último % del eje X)':
        'Steady-state phase (last % of the X axis)',
    'Fase:':
        'Phase:',
    'Fondo de la imagen:':
        'Image background:',
    'Fondo oscuro':
        'Dark background',
    'Formato de exportación:':
        'Export format:',
    'Formatos soportados: `.pdb`, `.ent`, `.cif` o `.mmcif` (RCSB, Boltz-2, AlphaFold 3, modelos homólogos).':
        'Supported formats: `.pdb`, `.ent`, `.cif` or `.mmcif` (RCSB, Boltz-2, AlphaFold 3, homology models).',
    'Gasteiger (rápido, menos preciso)':
        'Gasteiger (fast, less accurate)',
    'Genera un paquete en Python listo para ejecutar en clústeres GPU (SLURM) o estaciones de trabajo. Parametriza automáticamente proteínas con AMBER y ligandos pequeños con OpenFF 2.1.0.':
        'Generates a Python package ready to run on GPU clusters (SLURM) or workstations. Proteins are parameterised with AMBER and small ligands with OpenFF 2.1.0.',
    'Genera un paquete listo para simular: proteína con los H a pH (PDB2PQR/PROPKA), ligando parametrizado (GAFF2 + cargas AM1-BCC con acpype), archivos .mdp y un script reanudable con todo el flujo (pdb2gmx → caja → agua → iones → minimización → NVT → NPT → producción).':
        'Generates a ready-to-simulate package: protein with hydrogens at the chosen pH (PDB2PQR/PROPKA), parameterised ligand (GAFF2 + AM1-BCC charges with acpype), .mdp files and a resumable script with the whole workflow (pdb2gmx → box → water → ions → minimisation → NVT → NPT → production).',
    'Geometría de caja':
        'Box geometry',
    'Girar':
        'Spin',
    'Guardar trayectoria cada (ps)':
        'Save trajectory every (ps)',
    'Guía Rápida — BioDock Studio':
        'Quick guide — BioDock Studio',
    'Hidrofóbico':
        'Hydrophobic',
    'IC₅₀ estimada':
        'Estimated IC₅₀',
    'ID ligando #{0}:':
        'Ligand #{0} ID:',
    'ID(s) de cadena #{0}:':
        'Chain ID(s) #{0}:',
    'Imagen PNG (alta resolución)':
        'PNG image (high resolution)',
    'Incluir ligando(s) en el complejo (SMILES)':
        'Include ligand(s) in the complex (SMILES)',
    'Inestabilidad':
        'Instability',
    'Interacción π–catión':
        'π–cation interaction',
    'Intervalo analizado':
        'Analysed interval',
    'Ion monoatómico (.itp directo)':
        'Monatomic ion (direct .itp)',
    'Ki estimada':
        'Estimated Ki',
    'La caja cubre toda la proteína (docking ciego). Puedes reducirla y moverla a mano.':
        'The box covers the whole protein (blind docking). You can shrink it and move it by hand.',
    'Librerías opcionales no instaladas: `pip install ':
        'Optional libraries not installed: `pip install ',
    'LigPlot+ es una aplicación Java externa con licencia propia y no puede integrarse en la app; este PDB sirve como entrada.':
        'LigPlot+ is an external Java application with its own licence and cannot be embedded in the app; this PDB file is meant as its input.',
    'Ligando':
        'Ligand',
    'Ligando cristalográfico de referencia (superponer y calcular RMSD):':
        'Reference crystallographic ligand (superpose and compute RMSD):',
    'Ligando cristalográfico del PDB':
        'Crystallographic ligand from the PDB',
    'Ligando de referencia del bolsillo:':
        'Reference ligand for the pocket:',
    'Ligando(s) externo(s):':
        'External ligand(s):',
    'Ligando:':
        'Ligand:',
    'Ligando: carga neta {0:+d} · la topología GAFF la genera `acpype` en la máquina donde ejecutes GROMACS (lo hace `run_gromacs.sh`).':
        'Ligand: net charge {0:+d} · the GAFF topology is produced by `acpype` on the machine where you run GROMACS (`run_gromacs.sh` does it).',
    'Ligandos / Heteroátomos':
        'Ligands / heteroatoms',
    'Limita cuántas tareas del Job Array corren a la vez en la cola.':
        'Limits how many job-array tasks run at the same time in the queue.',
    'Longitud':
        'Length',
    'Los ajustes han cambiado: pulsa de nuevo «Analizar poses».':
        'The settings have changed: press «Analyse poses» again.',
    'Los ajustes han cambiado: pulsa de nuevo «Generar paquete GROMACS».':
        'The settings have changed: press «Generate GROMACS package» again.',
    'Los ajustes han cambiado: pulsa de nuevo «Generar paquete OpenMM».':
        'The settings have changed: press «Generate OpenMM package» again.',
    'Los ajustes han cambiado: pulsa de nuevo «Preparar ligando(s)».':
        'The settings have changed: press «Prepare ligand(s)» again.',
    'Los ajustes han cambiado: pulsa de nuevo «Preparar ligando».':
        'The settings have changed: press «Prepare ligand» again.',
    'Los ajustes han cambiado: pulsa de nuevo «Preparar receptor».':
        'The settings have changed: press «Prepare receptor» again.',
    'Los residuos excluidos automáticamente por `pdb2gmx` con AMBER requieren `.itp` propio (puedes generar `.itp` directos para iones o exportar el script para ACPYPE/AmberTools en el clúster).':
        'Residues that `pdb2gmx` excludes automatically with AMBER need their own `.itp` (you can generate `.itp` files directly for ions, or export the script for ACPYPE/AmberTools on the cluster).',
    'Líneas (Wireframe)':
        'Lines (wireframe)',
    'Magenta':
        'Magenta',
    'Margen alrededor del ligando (Å)':
        'Margin around the ligand (Å)',
    'Masa (u)':
        'Mass (u)',
    'Media':
        'Mean',
    'Meeko no pudo leer el PDBQT ({0}); se usa Open Babel.':
        'Meeko could not read the PDBQT file ({0}); falling back to Open Babel.',
    'Mejor RMSD entre todas: {0:.2f} Å (pose {1}). Método: {2}.':
        'Best RMSD among all poses: {0:.2f} Å (pose {1}). Method: {2}.',
    'Modelo #{0}':
        'Model #{0}',
    'Modelo cargado en BioDock Studio.':
        'Model loaded into BioDock Studio.',
    'Modelo de agua':
        'Water model',
    'Modelo del ensamble':
        'Ensemble model',
    'Mostrar interacciones ligando–proteína':
        'Show ligand–protein interactions',
    'Mostrar ligando en sticks (coloreado por pLDDT)':
        'Show the ligand as sticks (coloured by pLDDT)',
    'Mostrar ligando preparado: {0} ({1})':
        'Show prepared ligand: {0} ({1})',
    'Muy alta':
        'Very high',
    'Muy baja':
        'Very low',
    'Máximo':
        'Maximum',
    'Método de carga (acpype -c / antechamber -c)':
        'Charge method (acpype -c / antechamber -c)',
    'Método de entrada:':
        'Input method:',
    'Método de protonación:':
        'Protonation method:',
    'Método: {0} · ':
        'Method: {0} · ',
    'Métrica':
        'Metric',
    'Mínimo':
        'Minimum',
    'N/A (Monómero)':
        'N/A (monomer)',
    'NPT (ps)':
        'NPT (ps)',
    'NVT (ps)':
        'NVT (ps)',
    'NaCl (M)':
        'NaCl (M)',
    'Naranja':
        'Orange',
    'Negro':
        'Black',
    'Ninguna':
        'None',
    'No hay interacciones que dibujar.':
        'There are no interactions to draw.',
    'No hay ligando orgánico en las cadenas seleccionadas: no hay bolsillo que resaltar.':
        'There is no organic ligand in the selected chains: no pocket to highlight.',
    'No se detectaron interacciones en las poses analizadas.':
        'No interactions were detected in the analysed poses.',
    'No se detectaron interacciones para esta pose.':
        'No interactions were detected for this pose.',
    'No se detectaron interacciones para este ligando.':
        'No interactions were detected for this ligand.',
    'No se encontraron poses en el archivo.':
        'No poses were found in the file.',
    'No se encontraron poses válidas en el archivo subido.':
        'No valid poses were found in the uploaded file.',
    'No se encontraron residuos de aminoácidos en las cadenas seleccionadas.':
        'No amino-acid residues were found in the selected chains.',
    'No se encontró PDB extraído en la pestaña 1 para `{0}`; deberás aportar `{1}` en el HPC.':
        'No PDB extracted in tab 1 was found for `{0}`; you will have to provide `{1}` on the HPC.',
    'No se encontró ningún ejecutable de PyMOL: se entregará un ZIP con el script .pml.':
        'No PyMOL executable was found: a ZIP with the .pml script will be delivered instead.',
    'No se encontró un ejecutable de PyMOL.':
        'No PyMOL executable was found.',
    'No se pudieron leer los ligandos: {0}':
        'The ligands could not be read: {0}',
    'No se pudo aplicar el SMILES de plantilla ({0}).':
        'The template SMILES could not be applied ({0}).',
    'No se pudo auditar el modelo IA: {0}':
        'The AI model could not be audited: {0}',
    'No se pudo calcular el RMSD: {0}. Comprueba que la referencia sea el mismo ligando y que el receptor esté en el mismo sistema de coordenadas.':
        'The RMSD could not be computed: {0}. Check that the reference is the same ligand and that the receptor is in the same coordinate frame.',
    'No se pudo construir la molécula del ligando para el mapa 2D.':
        'The ligand molecule for the 2D map could not be built.',
    'No se pudo generar el mapa 2D: {0}':
        'The 2D map could not be generated: {0}',
    'No se pudo generar el paquete: {0}':
        'The package could not be generated: {0}',
    'No se pudo leer el archivo de poses: {0}':
        'The pose file could not be read: {0}',
    'No se pudo preparar el ligando: {0}':
        'The ligand could not be prepared: {0}',
    'No se pudo preparar el receptor: {0}':
        'The receptor could not be prepared: {0}',
    'No se pudo preparar «{0}»: {1}':
        '«{0}» could not be prepared: {1}',
    'No se pudo procesar el archivo estructural: {0}':
        'The structure file could not be processed: {0}',
    'Nombre de átomo':
        'Atom name',
    'Nombre/ID del trabajo:':
        'Job name/ID:',
    'Nº conf. en clúster':
        'No. conf. in cluster',
    'Nº interacciones':
        'No. of interactions',
    'Nº poses':
        'No. of poses',
    'Número de copias':
        'Number of copies',
    'Número de entidades proteicas distintas:':
        'Number of distinct protein entities:',
    'Número de ligandos:':
        'Number of ligands:',
    'Opacidad de la superficie':
        'Surface opacity',
    'Open Babel (rápido)':
        'Open Babel (fast)',
    'Origen del ligando:':
        'Ligand source:',
    'Origen: residuo no conservado en estructura `{0}`.':
        'Source: residue not kept in structure `{0}`.',
    'Otros cofactores / iones adicionales a conservar (códigos PDB, separados por comas):':
        'Other additional cofactors / ions to keep (PDB codes, comma-separated):',
    'PDB extraído de la pestaña 1 listo para incluirse como `{0}` en el ZIP.':
        'PDB extracted in tab 1, ready to be included as `{0}` in the ZIP file.',
    'PDB2PQR + PROPKA (recomendado)':
        'PDB2PQR + PROPKA (recommended)',
    'PDBQT generado con {0} · cargas {1}':
        'PDBQT produced with {0} · {1} charges',
    'PDBQT rígido: los H apolares se fusionan, como espera Vina.':
        'Rigid PDBQT: non-polar hydrogens are merged, as Vina expects.',
    'PLIP/PyMOL falló: {0}':
        'PLIP/PyMOL failed: {0}',
    'Palos (Sticks)':
        'Sticks',
    'Para un homodímero con la misma secuencia, escribe: A, B':
        'For a homodimer with the same sequence, type: A, B',
    'Partición SLURM (opcional):':
        'SLURM partition (optional):',
    'Paso de integración (fs)':
        'Integration time step (fs)',
    'Paso de tiempo (fs)':
        'Time step (fs)',
    'Pasos de minimización':
        'Minimisation steps',
    'Peso Molecular':
        'Molecular weight',
    'Polar':
        'Polar',
    'Por cadena':
        'By chain',
    'Por defecto (normalizado)':
        'Default (normalised)',
    'Porcentaje final de la trayectoria sobre el que se calculan la media y SD.':
        'Final percentage of the trajectory used to compute the mean and SD.',
    'Pose':
        'Pose',
    'Pose 1 (mejor afinidad): RMSD = {0:.2f} Å — {1}. Mejor RMSD entre todas: {2:.2f} Å (pose {3}). Método: {4}.':
        'Pose 1 (best affinity): RMSD = {0:.2f} Å — {1}. Best RMSD among all poses: {2:.2f} Å (pose {3}). Method: {4}.',
    'Pose a analizar:':
        'Pose to analyse:',
    'Pose {0}':
        'Pose {0}',
    'Pose {0}/{1}':
        'Pose {0}/{1}',
    'Pose:':
        'Pose:',
    'Poses a analizar':
        'Poses to analyse',
    'Prepara el receptor en la pestaña 🧪 (con PDB2PQR + PROPKA) para conservar los estados de protonación de His, Asp y Glu.':
        'Prepare the receptor in the 🧪 tab (with PDB2PQR + PROPKA) to preserve the protonation states of His, Asp and Glu.',
    'Prepara el receptor en la pestaña 🧪 (mejor con PDB2PQR + PROPKA) para conservar los estados de protonación de His, Asp y Glu. Sin él, `pdb2gmx` añadirá los H con sus valores por defecto.':
        'Prepare the receptor in the 🧪 tab (preferably with PDB2PQR + PROPKA) to preserve the protonation states of His, Asp and Glu. Without it, `pdb2gmx` will add hydrogens with its default values.',
    'Presión (bar)':
        'Pressure (bar)',
    'Prob. unión':
        'Binding prob.',
    'Probabilidad de unión (Binder)':
        'Binding probability (binder)',
    'Producción (ns)':
        'Production (ns)',
    'Propiedad del residuo':
        'Residue property',
    'Proteína':
        'Protein',
    'Proteína completa (docking ciego)':
        'Whole protein (blind docking)',
    'Proteína limpia del visor':
        'Clean protein from the viewer',
    'Proteína:':
        'Protein:',
    'Puente de agua':
        'Water bridge',
    'Puente de hidrógeno':
        'Hydrogen bond',
    'Puente salino':
        'Salt bridge',
    'Punto Isoeléctrico':
        'Isoelectric point',
    'PyMOL (.pse / .pml)':
        'PyMOL (.pse / .pml)',
    'PyMOL: ✅ módulo Python operativo (la sesión .pse la crea PLIP).':
        'PyMOL: ✅ Python module available (the .pse session is created by PLIP).',
    'RMSD l.b. (vs pose 1)':
        'RMSD l.b. (vs pose 1)',
    'RMSD u.b. (vs pose 1)':
        'RMSD u.b. (vs pose 1)',
    'RMSD vs cristal (Å)':
        'RMSD vs crystal (Å)',
    'Re-puntuación local / Minimización (--score_only + --local_only)':
        'Local re-scoring / Minimisation (--score_only + --local_only)',
    'Receptor (.pdb)':
        'Receptor (.pdb)',
    'Receptor protonado preparado (PDB2PQR/PROPKA)':
        'Prepared protonated receptor (PDB2PQR/PROPKA)',
    'Receptor protonado preparado (con H)':
        'Prepared protonated receptor (with H)',
    'Receptor:':
        'Receptor:',
    'Resaltar residuos del bolsillo (cercanos al ligando)':
        'Highlight pocket residues (close to the ligand)',
    'Resaltar residuos dentro de la caja':
        'Highlight residues inside the box',
    'Residuo':
        'Residue',
    'Residuos aa':
        'Residues (aa)',
    'Residuos no proteicos encontrados (selecciona cuáles conservar en el receptor):':
        'Non-protein residues found (select which ones to keep in the receptor):',
    'Resultado del docking:':
        'Docking result:',
    'Rotación automática':
        'Auto-rotate',
    'Runs totales':
        'Total runs',
    'Ruta del ejecutable de PyMOL (opcional)':
        'Path to the PyMOL executable (optional)',
    'SD (±)':
        'SD (±)',
    'SMILES (uno por línea; nombre opcional tras un espacio):':
        'SMILES (one per line; optional name after a space):',
    'SMILES de referencia (para los órdenes de enlace):':
        'Reference SMILES (for the bond orders):',
    'SMILES del ligando (opcional; restaura enlaces si el archivo no los trae)':
        'Ligand SMILES (optional; restores bonds if the file does not carry them)',
    'SMILES del ligando (opcional; restaura órdenes de enlace si subes un .pdbqt o .pdb):':
        'Ligand SMILES (optional; restores bond orders if you upload a .pdbqt or .pdb file):',
    'SMILES ligando #{0}:':
        'Ligand #{0} SMILES:',
    'SMILES pegados':
        'Pasted SMILES',
    'Se excluyeron cofactores/HETATM no soportados automáticamente por AMBER en `pdb2gmx`: **{0}** (requieren parametrización `.itp` propia).':
        'Cofactors/HETATM records not automatically supported by AMBER were excluded from `pdb2gmx`: **{0}** (they need their own `.itp` parameterisation).',
    'Se han detectado múltiples ligandos externos. Genera un paquete ZIP listo para clúster HPC o PC local con todos los `.pdbqt`, el receptor, la caja actual, un **SLURM Job Array** (`run_vina_hpc.sh`) y `run_vina.py --summarize` para obtener `ranking_vina.csv`.':
        'Several external ligands were detected. Generate a ZIP package ready for an HPC cluster or a local PC with every `.pdbqt`, the receptor, the current box, a **SLURM job array** (`run_vina_hpc.sh`) and `run_vina.py --summarize` to obtain `ranking_vina.csv`.',
    'Secuencia de aminoácidos (Generar scripts para HPC / Colab)':
        'Amino-acid sequence (generate scripts for HPC / Colab)',
    'Secuencia entidad #{0} (1 letra):':
        'Entity #{0} sequence (one-letter code):',
    'Selecciona al menos una cadena en el panel de limpieza para ver la estructura en 3D.':
        'Select at least one chain in the cleaning panel to see the structure in 3D.',
    'Selecciona al menos una cadena para mostrar el resumen y el visor 3D.':
        'Select at least one chain to show the summary and the 3D viewer.',
    'Seleccionar Cadena para análisis:':
        'Select the chain to analyse:',
    'Serie':
        'Series',
    'Si tienes PyMOL instalado (p. ej. PyMOLWin.exe), la app lo usa para crear el .pse a partir de un script con las interacciones (colores y estilo propios de la app).':
        "If you have PyMOL installed (e.g. PyMOLWin.exe), the app uses it to create the .pse file from a script with the interactions (using the app's own colours and style).",
    'Sigma (nm)':
        'Sigma (nm)',
    'Sin SMILES de referencia los enlaces se infieren por geometría (anillos sin dobles enlaces). Con red, la app lo descarga de RCSB.':
        'Without a reference SMILES the bonds are inferred from geometry (rings without double bonds). With network access, the app downloads it from RCSB.',
    'Sin SMILES se infieren los enlaces por geometría (menos fiable). Pega uno si lo conoces.':
        'Without a SMILES the bonds are inferred from geometry (less reliable). Paste one if you know it.',
    'Sin interfaz entre cadenas':
        'No interface between chains',
    'Sistema a simular (OpenMM):':
        'System to simulate (OpenMM):',
    'Sistema a simular:':
        'System to simulate:',
    'Solo proteína (apo)':
        'Protein only (apo)',
    'Suavizado (media móvil, puntos)':
        'Smoothing (moving average, points)',
    'Sube el archivo de resultados (por ejemplo `out.pdbqt` de Vina) o pega su contenido.':
        "Upload the results file (for example Vina's `out.pdbqt`) or paste its contents.",
    'Sube el modelo predicho (`.cif` o `.pdb`) y, opcionalmente, los archivos JSON devueltos por Boltz-2 / AlphaFold 3 (`confidence_*.json` y `affinity_*.json`) para evaluar pTM, ipTM, pLDDT y la afinidad de unión estimada.':
        'Upload the predicted model (`.cif` or `.pdb`) and, optionally, the JSON files returned by Boltz-2 / AlphaFold 3 (`confidence_*.json` and `affinity_*.json`) to assess pTM, ipTM, pLDDT and the estimated binding affinity.',
    'Sube el receptor (.pdb):':
        'Upload the receptor (.pdb):',
    'Sube la pose del ligando (.pdbqt, .sdf, .mol2, .pdb):':
        'Upload the ligand pose (.pdbqt, .sdf, .mol2, .pdb):',
    'Sube los archivos `.xvg` generados por GROMACS (`rmsd_protein.xvg`, `rmsd_ligand.xvg`, `rmsf.xvg`, `gyrate.xvg`, `hbond.xvg`, energía, temperatura...) para visualizar gráficas, calcular medias ± SD en fase estacionaria y exportar figuras listas para publicación.':
        'Upload the `.xvg` files produced by GROMACS (`rmsd_protein.xvg`, `rmsd_ligand.xvg`, `rmsf.xvg`, `gyrate.xvg`, `hbond.xvg`, energy, temperature...) to plot them, compute means ± SD over the steady-state phase and export publication-ready figures.',
    'Sube o selecciona primero el archivo .pdb del receptor.':
        'Upload or select the receptor .pdb file first.',
    'Sube primero el archivo de la pose del ligando.':
        'Upload the ligand pose file first.',
    'Sube tu archivo estructural (.pdb, .ent, .cif, .mmcif):':
        'Upload your structure file (.pdb, .ent, .cif, .mmcif):',
    'Sube uno o varios archivos `.xvg`:':
        'Upload one or more `.xvg` files:',
    'Subir archivo .pdb del receptor':
        'Upload the receptor .pdb file',
    'Subir archivo local (.pdb / .cif)':
        'Upload local file (.pdb / .cif)',
    'Subir otro PDB':
        'Upload another PDB',
    'Superficie + Cartoon':
        'Surface + cartoon',
    'Tamaño del ligando ≈ {0:.1f} Å (distancia máxima entre átomos).':
        'Ligand size ≈ {0:.1f} Å (maximum distance between atoms).',
    'Tareas simultáneas máx. (%N):':
        'Max. simultaneous tasks (%N):',
    'Tema oscuro en gráficas':
        'Dark theme in plots',
    'Temperatura (K)':
        'Temperature (K)',
    'Tipo':
        'Type',
    'Tipo de cálculo con AutoDock Vina:':
        'AutoDock Vina calculation type:',
    'Tipo de átomo (acpype -a / antechamber -at)':
        'Atom type (acpype -a / antechamber -at)',
    'Tipos de interacción:':
        'Interaction types:',
    'Tipos:':
        'Types:',
    'Torsiones':
        'Torsions',
    'Transparente':
        'Transparent',
    'Tubo (trace)':
        'Tube (trace)',
    'Un SDF/MOL2/SMI puede contener varios ligandos (se preparan todos).':
        'An SDF/MOL2/SMI file may contain several ligands (all of them are prepared).',
    'Unidades: log₁₀(µM)':
        'Units: log₁₀(µM)',
    'Usa 1 para un monómero u homodímero (indicando ids A,B), o ≥2 para complejos heteroméricos.':
        'Use 1 for a monomer or homodimer (giving ids A,B), or ≥2 for heteromeric complexes.',
    'Valor bruto Boltz-2':
        'Raw Boltz-2 value',
    'Ventana de promediado ({0}):':
        'Averaging window ({0}):',
    'Ver / descargar uno:':
        'View / download one:',
    'Vina avisa con cajas > 27 000 Å³: la búsqueda pierde eficacia. Reduce la caja o sube `exhaustiveness`.':
        'Vina warns about boxes > 27,000 Å³: the search loses efficiency. Shrink the box or raise `exhaustiveness`.',
    'Volumen: {0:,.0f} Å³':
        'Volume: {0:,.0f} Å³',
    'Z (núm. atómico)':
        'Z (atomic no.)',
    '`. Open Babel es imprescindible; RDKit mejora el ligando (órdenes de enlace), Meeko genera el mejor PDBQT de ligando y PDB2PQR+PROPKA la mejor protonación de proteína.':
        '`. Open Babel is essential; RDKit improves the ligand (bond orders), Meeko produces the best ligand PDBQT and PDB2PQR+PROPKA the best protein protonation.',
    '`{0}.pdbqt` (pulsa «Preparar ligando»)':
        '`{0}.pdbqt` (press «Prepare ligand»)',
    '`{0}_receptor.pdbqt` (pulsa «Preparar receptor»)':
        '`{0}_receptor.pdbqt` (press «Prepare receptor»)',
    'calculada (phi/psi)':
        'computed (phi/psi)',
    'conservadas':
        'kept',
    'conservados':
        'kept',
    'cristalográfico':
        'crystallographic',
    'ej. gpu':
        'e.g. gpu',
    'ej. standard':
        'e.g. standard',
    'eliminadas':
        'removed',
    'eliminados':
        'removed',
    'externo, centrado en la caja':
        'external, centred on the box',
    'ipTM (Interfaz)':
        'ipTM (Interface)',
    'log₁₀(IC₅₀ µM)':
        'log₁₀(IC₅₀ µM)',
    'pH de protonación':
        'Protonation pH',
    'pLDDT medio (Ligando)':
        'Mean pLDDT (Ligand)',
    'pLDDT medio (Proteína)':
        'Mean pLDDT (Protein)',
    'pLDDT medio proteína':
        'Mean protein pLDDT',
    'pTM (Plegamiento global)':
        'pTM (Global fold)',
    'pTM cadena':
        'Chain pTM',
    'registros del PDB':
        'PDB records',
    'sin correspondencia entre átomos':
        'no correspondence between atoms',
    '{0} (sin proteína)':
        '{0} (no protein)',
    '{0} kDa':
        '{0} kDa',
    '{0} poses · lectura con: {1}':
        '{0} poses · read with: {1}',
    '{0} residuos a ≤ {1:.1f} Å de {2}: ':
        '{0} residues within {1:.1f} Å of {2}: ',
    "¡Estructura de '{0}' cargada con éxito!":
        "Structure '{0}' loaded successfully!",
    'Ácido (−)':
        'Acidic (−)',
    'Átomos':
        'Atoms',
    'Átomos (con H)':
        'Atoms (with H)',
    'Átomos H':
        'H atoms',
    'Átomos en PDBQT':
        'Atoms in PDBQT',
    'Úsalo para introducir manualmente códigos de residuos adicionales.':
        'Use this to enter additional residue codes by hand.',
    'ΔG aprox. (kcal/mol)':
        'ΔG approx. (kcal/mol)',
    'ΔG estimado (Boltz-2)':
        'Estimated ΔG (Boltz-2)',
    '• **Aguas:** `{0}` detectadas → {1}':
        '• **Waters:** `{0}` detected → {1}',
    '• **Cadenas activas:** `{0}`':
        '• **Active chains:** `{0}`',
    '• **Iones:** `{0}` detectados → {1}':
        '• **Ions:** `{0}` detected → {1}',
    '• **No proteicos separados (candidatos a ligando):** `{0}` {1}':
        '• **Non-protein residues split off (ligand candidates):** `{0}` {1}',
    '• **Residuos de aminoácido:** `{0}`':
        '• **Amino-acid residues:** `{0}`',
    '…o pega aquí el contenido':
        '…or paste the contents here',
    'ℹ️ **Monómero con plegamiento global fiable (pTM = {0:.3f}):** Revisa en el visor 3D que las regiones flexibles (amarillo/naranja) no afecten al bolsillo de unión.':
        'ℹ️ **Monomer with a reliable global fold (pTM = {0:.3f}):** Check in the 3D viewer that the flexible regions (yellow/orange) do not affect the binding pocket.',
    'ℹ️ Cofactores exportados con cargas neutras 0.000 (AutoDock Vina no las usa en su scoring).':
        'ℹ️ Cofactors exported with neutral charges 0.000 (AutoDock Vina does not use them in its scoring).',
    'ℹ️ Cofactores parametrizados con cargas MMFF94 (Gasteiger no soportado).':
        'ℹ️ Cofactors parameterised with MMFF94 charges (Gasteiger not supported).',
    'ℹ️ Introduce un código de **1 a 3 caracteres** (ej. `PQQ`).':
        'ℹ️ Enter a code of **1 to 3 characters** (e.g. `PQQ`).',
    'ℹ️ Meeko omitido ({0}); PDBQT generado con Open Babel.':
        'ℹ️ Meeko skipped ({0}); PDBQT generated with Open Babel.',
    'ℹ️ Plantilla SMILES no aplicada ({0}). Se han inferido enlaces con Open Babel y revisado valencias.':
        'ℹ️ SMILES template not applied ({0}). Bonds were inferred with Open Babel and valences checked.',
    "ℹ️ Tipo de átomo 'Se' mapeado a 'S' en el PDBQT para compatibilidad con AutoDock Vina.":
        "ℹ️ Atom type 'Se' mapped to 'S' in the PDBQT for AutoDock Vina compatibility.",
    '≤ 2 Å':
        '≤ 2 Å',
    '▶️ run_gromacs.sh (flujo completo)':
        '▶️ run_gromacs.sh (full workflow)',
    '▶️ run_openmm.sh (SLURM)':
        '▶️ run_openmm.sh (SLURM)',
    '⚗️ Preparar ligando':
        '⚗️ Prepare ligand',
    '⚗️ Preparar ligando(s)':
        '⚗️ Prepare ligand(s)',
    '⚗️ Preparar receptor':
        '⚗️ Prepare receptor',
    '⚙️ Parámetros .mdp':
        '⚙️ .mdp parameters',
    '⚠️ **Interfaz de confianza intermedia (0.60 ≤ ipTM < 0.80):** Conviene validar la pose mediante redocking con AutoDock Vina o relajación con dinámica molecular.':
        '⚠️ **Interface of intermediate confidence (0.60 ≤ ipTM < 0.80):** It is advisable to validate the pose by redocking with AutoDock Vina or by relaxation with molecular dynamics.',
    '⚠️ **Ligando no convencional detectado:** `{0}` (nombre normalizado por defecto: `{1}`).':
        '⚠️ **Unconventional ligand detected:** `{0}` (default normalised name: `{1}`).',
    '⚠️ **Monómero con pTM bajo ({0:.3f}):** Posible incertidumbre en la orientación relativa entre dominios o regiones desordenadas extensas.':
        '⚠️ **Monomer with low pTM ({0:.3f}):** Possible uncertainty in the relative orientation between domains, or extensive disordered regions.',
    '⚠️ Aún no has preparado el receptor en esta sesión: el paquete incluirá los ligandos y scripts, pero pulsa «Preparar receptor» arriba para incluir también `{0}_receptor.pdbqt` en el ZIP.':
        '⚠️ You have not prepared the receptor in this session yet: the package will include the ligands and scripts, but press «Prepare receptor» above to also include `{0}_receptor.pdbqt` in the ZIP.',
    '⚠️ Aún no has preparado: ':
        '⚠️ Not prepared yet: ',
    '⚠️ El archivo JSON subido en la ranura de afinidad no contiene `affinity_probability_binary` ni `affinity_pred_value`. Asegúrate de subir el archivo `affinity_<nombre>.json`.':
        '⚠️ The JSON file uploaded in the affinity slot contains neither `affinity_probability_binary` nor `affinity_pred_value`. Make sure you upload the `affinity_<name>.json` file.',
    '⚠️ Enlaces y órdenes inferidos por geometría: revisa el resultado (un SMILES correcto da un resultado mucho más fiable).':
        '⚠️ Bonds and bond orders inferred from geometry: check the result (a correct SMILES gives a far more reliable result).',
    '⚠️ Entrada 2D sin estereoquímica definida en {0} centro(s) quiral(es); ETKDG asignó una configuración al azar.':
        '⚠️ 2D input with undefined stereochemistry at {0} chiral centre(s); ETKDG assigned a configuration at random.',
    '⚠️ Has cargado un ligando externo desde archivo/SMILES: asegúrate de que conserve las coordenadas 3D dentro del bolsillo (p. ej. un `.sdf`/`.pdb` extraído de Boltz-2), ya que `--local_only` no busca el sitio activo desde cero.':
        '⚠️ You have loaded an external ligand from a file/SMILES: make sure it keeps 3D coordinates inside the pocket (e.g. an `.sdf`/`.pdb` extracted from Boltz-2), since `--local_only` does not search for the active site from scratch.',
    '⚠️ Introduce al menos una secuencia de aminoácidos arriba para generar los archivos de configuración.':
        '⚠️ Enter at least one amino-acid sequence above to generate the configuration files.',
    '⚠️ No se encontraron coordenadas atómicas válidas para calcular la caja de docking.':
        '⚠️ No valid atomic coordinates were found to compute the docking box.',
    '⚠️ No se pudieron calcular cargas Gasteiger (elemento no soportado como Se/B); se aplicó MMFF94 como alternativa.':
        '⚠️ Gasteiger charges could not be computed (unsupported element such as Se/B); MMFF94 was applied instead.',
    '⚠️ No se pudieron calcular cargas Gasteiger ni MMFF94; se exporta con cargas neutras (Vina las ignora).':
        '⚠️ Neither Gasteiger nor MMFF94 charges could be computed; exported with neutral charges (Vina ignores them).',
    '⚠️ Nota: AlphaFold2 solo modela cadenas proteicas; los ligandos SMILES se omiten en su FASTA.':
        '⚠️ Note: AlphaFold2 only models protein chains; SMILES ligands are omitted from its FASTA.',
    '⚠️ RDKit directo desde SMILES falló ({0}); se usa flujo estándar.':
        '⚠️ RDKit straight from SMILES failed ({0}); the standard workflow is used.',
    '⚠️ RDKit no pudo generar el 3D ({0}); se usa Open Babel.':
        '⚠️ RDKit could not generate the 3D structure ({0}); Open Babel is used.',
    '⚠️ SMILES sin estereoquímica definida en {0} centro(s) quiral(es); ETKDG asignó una configuración al azar.':
        '⚠️ SMILES with undefined stereochemistry at {0} chiral centre(s); ETKDG assigned a configuration at random.',
    '⚠️ Se han eliminado caracteres no alfanuméricos o excedentes (>3).':
        '⚠️ Non-alphanumeric or surplus characters (>3) were removed.',
    '⚠️ la pose de mejor afinidad no reproduce la experimental':
        '⚠️ the best-affinity pose does not reproduce the experimental one',
    '⚡ OpenMM':
        '⚡ OpenMM',
    '✅ **Interfaz de alta confianza (ipTM ≥ 0.80):** La geometría de unión entre subunidades/ligando es sólida para análisis de interacciones o dinámica molecular.':
        '✅ **High-confidence interface (ipTM ≥ 0.80):** The binding geometry between subunits/ligand is solid for interaction analysis or molecular dynamics.',
    '✅ **Monómero de muy alta confianza (pTM = {0:.3f}, pLDDT medio = {1:.1f}):** Plegamiento global sólido y apto para usar como receptor en docking molecular (Pestaña 3) o dinámica molecular.':
        '✅ **Very high confidence monomer (pTM = {0:.3f}, mean pLDDT = {1:.1f}):** Solid global fold, suitable for use as a receptor in molecular docking (Tab 3) or molecular dynamics.',
    '✅ Cofactores conservados incluidos en el receptor rígido.':
        '✅ Kept cofactors included in the rigid receptor.',
    '✅ Conformación 3D generada con ETKDG + MMFF respetando la estereoquímica del SMILES.':
        '✅ 3D conformation generated with ETKDG + MMFF respecting the stereochemistry of the SMILES.',
    '✅ Conformación 3D generada con ETKDG + MMFF respetando la estereoquímica.':
        '✅ 3D conformation generated with ETKDG + MMFF respecting the stereochemistry.',
    '✅ Conformación 3D generada con Open Babel (MMFF94).':
        '✅ 3D conformation generated with Open Babel (MMFF94).',
    '✅ Paquete OpenMM generado correctamente.':
        '✅ OpenMM package generated successfully.',
    '✅ Paquete generado.':
        '✅ Package generated.',
    '✅ Protonación con Open Babel a pH {0} (modelo simple de pKa; para His, Cys o sitios activos críticos es preferible PDB2PQR+PROPKA).':
        '✅ Protonation with Open Babel at pH {0} (simple pKa model; for His, Cys or critical active sites PDB2PQR+PROPKA is preferable).',
    '✅ Protonación con PDB2PQR + PROPKA a pH {0}.':
        '✅ Protonation with PDB2PQR + PROPKA at pH {0}.',
    '✅ redocking exitoso':
        '✅ successful redocking',
    '✅ Órdenes de enlace asignados con la plantilla SMILES.':
        '✅ Bond orders assigned with the SMILES template.',
    '❌ **Interfaz de baja confianza (ipTM < 0.60):** Posible artefacto de colocación; no uses esta pose directamente sin validación experimental o docking independiente.':
        '❌ **Low-confidence interface (ipTM < 0.60):** Possible placement artefact; do not use this pose directly without experimental validation or independent docking.',
    '🌐 **Predicción de tipo de proteína:** Clasificada probablemente como **Proteína de Membrana** (indicios detectados: *{0}*). Ten en cuenta que para simulaciones de dinámica molecular requerirá una balsa lipídica o membrana bicapa.':
        '🌐 **Protein type prediction:** Probably classified as a **Membrane Protein** (clues detected: *{0}*). Bear in mind that molecular dynamics simulations will require a lipid raft or bilayer membrane.',
    '🐍 Código del script Python (run_openmm.py)':
        '🐍 Python script code (run_openmm.py)',
    '👁️ Visor 3D & Preparación':
        '👁️ 3D Viewer & Preparation',
    '👁️ Vista previa del archivo `.yaml` (Boltz-2)':
        '👁️ Preview of the `.yaml` file (Boltz-2)',
    '👆 Arrastra aquí tus archivos `.xvg` devueltos por el clúster (por ejemplo, los generados automáticamente al final de `run_gromacs.sh`).':
        '👆 Drag here the `.xvg` files returned by the cluster (for example, those generated automatically at the end of `run_gromacs.sh`).',
    '👆 Carga primero una estructura en la pestaña **Visor 3D & Preparación** (y selecciona al menos una cadena) para analizar su secuencia y propiedades fisicoquímicas.':
        '👆 Load a structure first in the **3D Viewer & Preparation** tab (and select at least one chain) to analyse its sequence and physicochemical properties.',
    '👆 Carga primero una estructura en la pestaña **Visor 3D & Preparación** (y selecciona al menos una cadena) para preparar el receptor y los ligandos.':
        '👆 Load a structure first in the **3D Viewer & Preparation** tab (and select at least one chain) to prepare the receptor and the ligands.',
    '👆 Carga primero una estructura en la sección superior (código RCSB o archivo `.pdb` / `.cif`) para usar el visor 3D y limpiar la proteína.':
        '👆 Load a structure first in the section above (RCSB code or `.pdb` / `.cif` file) to use the 3D viewer and clean the protein.',
    '💡 **Consejo:** Marca abajo únicamente los cofactores (ej. NAP) e iones (ej. CA) que quieras mantener fijos en la proteína. Los residuos no proteicos que **dejes desmarcados** se podrán extraer y usar por separado como **ligando cristalográfico** en la preparación del docking.':
        '💡 **Tip:** Tick below only the cofactors (e.g. NAP) and ions (e.g. CA) you want to keep fixed in the protein. The non-protein residues you **leave unticked** can be extracted and used separately as a **crystallographic ligand** when preparing the docking.',
    '💡 **Modo Re-puntuación / Minimización local:** Ideal para complejos predichos por **Boltz-2 / AlphaFold 3** o poses cristalográficas. Evalúa la energía física (ΔG) de la pose exacta (`--score_only`) y relaja localmente pequeños choques estéricos (`--local_only`) sin sacar el ligando del bolsillo.':
        '💡 **Re-scoring / Local minimisation mode:** Ideal for complexes predicted by **Boltz-2 / AlphaFold 3** or for crystallographic poses. It evaluates the physical energy (ΔG) of the exact pose (`--score_only`) and locally relaxes small steric clashes (`--local_only`) without taking the ligand out of the pocket.',
    '💡 Asegúrate de que el archivo `.pdb` subido ya contenga los hidrógenos y estados de protonación deseados (p. ej. `protein_amber.pdb`).':
        '💡 Make sure the uploaded `.pdb` file already contains the desired hydrogens and protonation states (e.g. `protein_amber.pdb`).',
    '💧 **Predicción de tipo de proteína:** Proteína globular / soluble estándar (no se han detectado marcadores típicos de membrana en los registros del PDB).':
        '💧 **Protein type prediction:** Standard globular / soluble protein (no typical membrane markers were detected in the PDB records).',
    '📄 Archivos del paquete':
        '📄 Package files',
    '📈 Resultados de Docking':
        '📈 Docking Results',
    '📉 Análisis DM (.xvg)':
        '📉 MD Analysis (.xvg)',
    '📊 Propiedades Fisicoquímicas & Secuencia':
        '📊 Physicochemical Properties & Sequence',
    '📋 Resumen de todas las poses':
        '📋 Summary of all poses',
    '📌 **Estructura activa:** *Ninguna cargada (puedes cargar una en la primera pestaña o subir archivos directamente en Análisis / MD)*':
        '📌 **Active structure:** *None loaded (you can load one in the first tab or upload files directly in Analysis / MD)*',
    '📌 **Estructura activa:** `{0}`{1}':
        '📌 **Active structure:** `{0}`{1}',
    '📓 `Colab.ipynb` (Sin HPC)':
        '📓 `Colab.ipynb` (no HPC)',
    '📖 Contenido del ZIP y cómo ejecutarlo (Google Colab / PC local / SLURM)':
        '📖 Contents of the ZIP and how to run it (Google Colab / local PC / SLURM)',
    '📖 Contenido del paquete de cribado y cómo ejecutarlo (Google Colab / PC local / SLURM)':
        '📖 Contents of the screening package and how to run it (Google Colab / local PC / SLURM)',
    '📘 Guía de ayuda (.html)':
        '📘 Help guide (.html)',
    '📝 **Mapeo activo de ligandos:** ':
        '📝 **Active ligand mapping:** ',
    '📤 Exportar imagen PNG / ChimeraX / PyMOL':
        '📤 Export PNG / ChimeraX / PyMOL image',
    '📥 Complejo proteína–ligando (.pdb) para LigPlot+ / PyMOL':
        '📥 Protein–ligand complex (.pdb) for LigPlot+ / PyMOL',
    '📥 Complejo receptor + pose (.pdb)':
        '📥 Receptor + pose complex (.pdb)',
    '📥 Descargar FASTA (cadenas seleccionadas)':
        '📥 Download FASTA (selected chains)',
    '📥 Descargar Proteína Limpia (.pdb)':
        '📥 Download Clean Protein (.pdb)',
    '📥 Descargar Residuos No Conservados (.pdb)':
        '📥 Download Non-kept Residues (.pdb)',
    '📥 Descargar modelo convertido a .pdb (pLDDT en B-factor)':
        '📥 Download model converted to .pdb (pLDDT in B-factor)',
    '📥 Descargar paquete ChimeraX (.zip)':
        '📥 Download ChimeraX package (.zip)',
    '📥 Descargar paquete GROMACS (.zip)':
        '📥 Download GROMACS package (.zip)',
    '📥 Descargar paquete OpenMM (.zip)':
        '📥 Download OpenMM package (.zip)',
    '📥 Descargar tabla estadística (.csv)':
        '📥 Download statistics table (.csv)',
    '📥 Descargar {0}':
        '📥 Download {0}',
    '📥 Ligando (.pdb con H)':
        '📥 Ligand (.pdb with H)',
    '📥 Ligando (.pdbqt)':
        '📥 Ligand (.pdbqt)',
    '📥 Ligando (.sdf, con H a pH)':
        '📥 Ligand (.sdf, with H at pH)',
    '📥 Mapa 2D (.svg)':
        '📥 2D map (.svg)',
    '📥 PNG 300 DPI ({0}.png)':
        '📥 PNG 300 DPI ({0}.png)',
    '📥 Pose (.sdf)':
        '📥 Pose (.sdf)',
    '📥 Receptor (.pdbqt)':
        '📥 Receptor (.pdbqt)',
    '📥 Receptor protonado (.pdb)':
        '📥 Protonated receptor (.pdb)',
    '📥 Vectorial SVG ({0}.svg)':
        '📥 Vector SVG ({0}.svg)',
    '📦 Generar paquete GROMACS':
        '📦 Generate GROMACS package',
    '📦 Generar paquete OpenMM':
        '📦 Generate OpenMM package',
    '📦 Todos los PDBQT (.zip)':
        '📦 All PDBQT files (.zip)',
    '📦 Todos los SDF (.zip)':
        '📦 All SDF files (.zip)',
    '🔍 Desglose por modelo del ensamble de afinidad (Boltz-2)':
        '🔍 Per-model breakdown of the affinity ensemble (Boltz-2)',
    '🔎 Reintentar búsqueda en RCSB':
        '🔎 Retry the RCSB search',
    '🔗 **{0} entidad(es) no conservada(s)** disponible(s) en memoria para seleccionar como **ligando cristalográfico** en la pestaña de preparación del docking.':
        '🔗 **{0} non-kept entity(ies)** available in memory to select as a **crystallographic ligand** in the docking preparation tab.',
    '🔴 B alto (móvil, ≥80 Å²) → 🔵 B bajo (rígido, ≤10 Å²)':
        '🔴 High B (mobile, ≥80 Å²) → 🔵 Low B (rigid, ≤10 Å²)',
    '🔴 Hélice α · 🟡 Lámina β · ⚫ Lazo':
        '🔴 α-helix · 🟡 β-sheet · ⚫ Loop',
    '🔴 pLDDT bajo (<50) → 🔵 pLDDT alto (>90) [Escala IA detectada]':
        '🔴 Low pLDDT (<50) → 🔵 High pLDDT (>90) [AI scale detected]',
    '🖥️ Script para parametrizar en el superordenador (ACPYPE / AmberTools)':
        '🖥️ Script to parameterise on the supercomputer (ACPYPE / AmberTools)',
    '🗺️ Mapa 2D de interacciones':
        '🗺️ 2D interaction map',
    '🟠 Hidrofóbico · 🟢 Polar · 🔵 Básico (+) · 🔴 Ácido (−)':
        '🟠 Hydrophobic · 🟢 Polar · 🔵 Basic (+) · 🔴 Acidic (−)',
    '🟢 Ligando cristalográfico · 🟣 Ligando externo (centrado) · 🔷 Caja y residuos dentro de ella':
        '🟢 Crystallographic ligand · 🟣 External ligand (centred) · 🔷 Box and residues inside it',
    '🧩 Generar sesión de PyMOL (.pse)':
        '🧩 Generate PyMOL session (.pse)',
    '🧩 Generar sesión de PyMOL (.pse) de esta pose':
        '🧩 Generate PyMOL session (.pse) for this pose',
    '🧪 Preparación Docking (Vina)':
        '🧪 Docking Preparation (Vina)',
    '🧬 Cargar como estructura activa (Visor / Docking / DM)':
        '🧬 Load as active structure (Viewer / Docking / MD)',
    '🧬 GROMACS':
        '🧬 GROMACS',
}

# Textos que se dejan igual en ingles (SMILES, secuencias de ejemplo):
#   'CC(=O)Oc1ccccc1C(=O)O'
#   'MKTAYIAKQRQISFVKSHF...'

USER_GUIDE_EN = r"""# 📘 Quick User Guide — BioDock Studio

**BioDock Studio** is an all-in-one platform for inspecting biomolecular structures, preparing AI prediction, molecular docking and molecular dynamics calculations, and analysing their results (on a local PC / Google Colab as well as on HPC clusters with SLURM).

---

## 🗺️ Map of the 7 tabs

### 1. 👁️ 3D Viewer & Preparation
* **Loading structures:**
  * **PDB code (RCSB):** Direct download by 4-character code (e.g. `1HSG`).
  * **Local file (`.pdb` / `.cif`):** Load your own structures or AI-generated models.
  * **Amino-acid sequence (HPC / Colab):** Generates multi-entity `.yaml` files (proteins + SMILES ligands), `.fasta`, SLURM scripts and Google Colab notebooks for **Boltz-2**, **AlphaFold2** and **Rosetta**.
  * **AI Confidence Auditor:** Evaluates **Boltz-2 / AlphaFold 3** models (`.cif`/`.pdb` + `confidence_*.json` + `affinity_*.json`), showing `pTM`, `ipTM`, `pLDDT`, estimated $\Delta G$ and $\text{IC}_{50}$, and lets you load the model as the active structure.
* **Cleaning and filtering:** Chain selection, removal of waters (`HOH`) and ions, and selective retention of essential cofactors (e.g. `NAP`, `HEM`, `ZN`) so they stay fixed in the receptor.
* **3D viewer and interactions:** *Cartoon* and surface representations, binding pocket, interaction detection with **PLIP** (H-bonds, hydrophobic contacts, $\pi$-stacking, salt bridges...), 2D map and export to **PNG**, **ChimeraX (`.cxc`)** and **PyMOL (`.pse`/`.pml`)**.

### 2. 📊 Physicochemical Properties & Sequence
* **RCSB metadata:** Experimental method, resolution, organism, expression system and automatic detection of membrane proteins.
* **Sequence analysis:** Molecular weight, isoelectric point ($pI$), instability index, aromaticity, percentage of $\alpha$-helix / $\beta$-sheet and export to **FASTA**.

### 3. 🧪 Docking Preparation (Vina)
* **Ligand preparation:** Protonation at physiological pH, bond-order assignment from SMILES, 3D conformation (ETKDG/MMFF94) and export to `.sdf` and `.pdbqt` (Meeko / Open Babel). It supports crystallographic ligands, multi-molecule files (`.sdf`, `.mol2`, `.smi`) or pasted SMILES.
* **Receptor preparation:** Advanced protonation with **PDB2PQR + PROPKA** (or a quick one with Open Babel) and generation of the rigid `.pdbqt` receptor including the kept cofactors.
* **Docking box (*Grid Box*) and export:** Interactive visual adjustment of centre and dimensions, volume calculation and download of `.zip` packages ready to run on a **local PC** (`run_vina.py`) or an **HPC cluster** (`SLURM` / *Job Array*), in **global docking** mode as well as **re-scoring / local minimisation** mode (`--score_only` + `--local_only`).

### 4. 📈 Docking Results
* Reading of output poses (`.pdbqt`, `.sdf`, `.pdb`), energy table ($\Delta G$ in kcal/mol) and estimated inhibition constant ($K_i$).
* **RMSD** calculation against the crystallographic ligand (*redocking* validation, criterion $\le 2.0\text{ \AA}$).
* 3D inspection and 2D interaction map pose by pose, comparative residues $\times$ poses matrix and export to PNG, ChimeraX or PyMOL.

### 5. 🧬 GROMACS (Molecular Dynamics)
* Generates a complete, resumable package (`run_gromacs.sh`) with AMBER naming (`HID`/`HIE`/`HIP`/`ASH`/`GLH`/`CYX`), ligand parameterisation (`acpype` + GAFF2/AM1-BCC), `.mdp` files (minimisation, NVT, NPT and production) and automatic post-processing to `md_dry.pdb`, `md_dry.xtc` and `.xvg` metrics.

### 6. ⚡ OpenMM (Molecular Dynamics on GPU)
* Generates a Python package (`run_openmm.py`) equivalent to the GROMACS protocol, using AMBER force fields + **OpenFF 2.1.0** for the ligand, ready to run on a **local GPU**, **SLURM** or **Google Colab** (`.ipynb`), producing at the end the same `.xvg` files and water-free trajectories.

### 7. 📉 MD Analysis (`.xvg`)
* Upload the `.xvg` files produced by GROMACS or OpenMM (`rmsd_protein.xvg`, `rmsd_ligand.xvg`, `rmsf.xvg`, `gyrate.xvg`, `hbond.xvg`...).
* It automatically computes means and standard deviations over the stationary phase, exports the statistical summary to `.csv` and produces publication-ready plots in **PNG (300 DPI)** and **vector SVG**.

---

## 🔄 Recommended workflows

1. **AI prediction → Physical validation:**
   * Tab 1 (Sequences → Boltz-2) → AI Confidence Auditor → Load active model → Tab 3 (Vina local re-scoring) or Tab 5/6 (Molecular Dynamics).
2. **Classical docking and Virtual Screening:**
   * Tab 1 (Load PDB and clean) → Tab 3 (Prepare receptor, ligands and box → download `.zip`) → Run Vina → Tab 4 (Analyse poses and RMSD).
3. **Molecular Dynamics and Analysis:**
   * Tab 3 (Prepare receptor with PDB2PQR/PROPKA) → Tab 5 (GROMACS) or Tab 6 (OpenMM) → Run simulation → Tab 7 (Upload `.xvg` and export figures).
"""
