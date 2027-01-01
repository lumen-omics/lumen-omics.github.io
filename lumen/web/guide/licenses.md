# Licenses and credits

Lumen uses gene lists, models and example data made by others. Each keeps its own license. Please cite the source that a result names.

| Part | Source and license |
|---|---|
| Novae | Blampey et al. 2025. The code is BSD-3. The authors state no license for the weights, so Lumen does not hold a copy and reads them from the authors’ page. |
| Lunit ViT-S/16 for H&E images | Kang et al., CVPR 2023. Public license of Lunit, for non-commercial use only. Lumen does not hold a copy. The Python package reads it from huggingface.co when you call `lumen.images.pathology`. |
| PROGENy | Schubert et al. 2018, Apache 2.0. |
| CollecTRI | Müller-Dott et al. 2023, freely available. Each of its 12 sources keeps its own license. Lumen holds the part listed for commercial use. |
| connectomeDB2020 | Hou et al. 2020, MIT. |
| Hallmark gene sets | Liberzon et al. 2015, MSigDB, CC BY 4.0. |
| Mouse brain reference | Measurements by Zhang et al. 2023, CC BY 4.0. The cell type names follow the Allen whole mouse brain taxonomy, CC BY-NC 4.0: for non-commercial use only. |
| CellTypist | Dominguez Conde et al. 2022. The code is MIT. No model is included. Check the terms of the model you open. |
| BANKSY, CellCharter | Two groupings in the mouse hippocampus example were computed with pybanksy 1.3.5 (GPL-3) and CellCharter 0.4.0 (BSD-3). Lumen does not contain their code. |
| Example data | “About this dataset” names the source and license of each example. |

## What leaves your device

Your data stay in the browser. One step can use the network: if you choose Novae, Lumen reads the model from huggingface.co. The requests can show which of your genes the model knows, but no counts and no positions. Lumen asks before it does this.
