# protein-ai

ESMFold2 protein structure prediction starter project.

ESMFold2 단백질 구조 예측을 실행하기 위한 시작 프로젝트입니다.

## What This Project Does

This repository reads protein FASTA files from `sequences/`, validates amino acid sequences, runs Biohub ESMFold2 when the official runtime is installed, writes structure files to `pdb/`, and stores logs plus confidence metadata in `results/`.

이 저장소는 `sequences/`의 단백질 FASTA 파일을 읽고, 아미노산 서열을 검증한 뒤, 공식 Biohub ESMFold2 런타임이 설치되어 있으면 구조 예측을 실행합니다. 구조 파일은 `pdb/`에 저장하고 로그와 신뢰도 메타데이터는 `results/`에 저장합니다.

Official references used for this implementation:

- Biohub ESM repository: https://github.com/Biohub/esm
- ESMFold2 model page: https://biohub.ai/models/esmfold2
- ESMFold2 Colab tutorial: https://colab.research.google.com/github/biohub/esm/blob/main/cookbook/tutorials/esmfold2.ipynb
- Modal ESMFold2 example: https://modal.com/docs/examples/esmfold2

## Local Execution vs Server/API Execution

Local execution loads the ESMFold2 model on your own machine using the official documented imports:

```python
from esm.models.esmfold2 import ESMFold2InputBuilder, ProteinInput, StructurePredictionInput
from transformers.models.esmfold2.modeling_esmfold2 import ESMFold2Model
```

This requires a working Python environment, the Biohub `esm` package from GitHub, compatible PyTorch/CUDA packages, model downloads from Hugging Face, and a large GPU. The official local example loads `ESMFold2Model.from_pretrained("biohub/ESMFold2").cuda().eval()`. The scripts in this repo do not install those heavy GPU dependencies by default.

Server/API execution uses the Biohub Platform SDK path documented by Biohub:

```python
from esm.sdk.forge import SequenceStructureForgeInferenceClient
from esm.sdk.api import FoldingConfig
from esm.utils.structure.input_builder import ProteinInput, StructurePredictionInput
```

The Biohub Platform requires creating an API key in the Biohub developer console and passing it to the documented `token="<your API token>"` client argument. This project does not require proprietary credentials unless you choose the official API/server path.

로컬 실행은 사용자의 GPU에서 모델을 직접 불러옵니다. 서버/API 실행은 Biohub Platform SDK와 Biohub API 토큰을 사용합니다. 이 저장소는 기본 설치에서 무거운 GPU 런타임을 강제하지 않습니다.

## Why Termux on a Phone Is Not Practical

Phone Termux is useful for editing FASTA files, committing to GitHub, and launching remote workflows, but it is not practical for full local ESMFold2 inference. ESMFold2 depends on large model weights, GPU acceleration, CUDA-compatible PyTorch, and substantial memory. Android phones generally do not provide the CUDA GPU stack required by the documented local ESMFold2 path.

휴대폰 Termux는 FASTA 편집, GitHub 커밋, 원격 실행 준비에는 좋습니다. 그러나 전체 ESMFold2 로컬 추론에는 대용량 모델 가중치, CUDA GPU, 호환되는 PyTorch, 충분한 메모리가 필요하므로 현실적으로 어렵습니다.

## Install

Minimal CPU-safe tools for validation, batch orchestration, metadata, and viewing:

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

Optional GPU/API runtime, following Biohub official installation:

```bash
pip install -r requirements-gpu.txt
```

You must choose PyTorch/CUDA packages that match your GPU driver and machine. For Colab, run the official Biohub tutorial notebook linked above.

## Use With Codex CLI

From the repository root:

```bash
codex
```

Then ask Codex to add FASTA files under `sequences/`, run validation, or prepare a Colab/GPU-server run. Codex can safely run:

```bash
python scripts/validate_fasta.py
python scripts/batch_predict.py --allow-long
```

## Add FASTA Sequences

Place `.fasta` or `.fa` files in `sequences/`.

Example:

```text
>my_protein
MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQA
```

For multiple protein chains, use multiple FASTA records. The official ESMFold2 examples show biomolecular complexes and multiple sequence inputs. This project maps protein FASTA records to protein chains `A`, `B`, `C`, etc. Non-protein DNA/RNA/ligand inputs are not inferred from plain FASTA by this script.

여러 단백질 체인은 여러 FASTA record로 넣을 수 있습니다. 이 프로젝트는 각 단백질 record를 체인 `A`, `B`, `C`처럼 매핑합니다.

## Validate FASTA

```bash
python scripts/validate_fasta.py
```

Rejects invalid amino acid characters and prints sequence names, lengths, and warnings.

## Run One Prediction

Local GPU mode:

```bash
python scripts/predict_esmfold2.py --fasta sequences/example.fasta --out pdb/ --results results/ --backend local
```

Biohub Platform mode:

```bash
python scripts/predict_esmfold2.py --fasta sequences/example.fasta --out pdb/ --results results/ --backend biohub --token "<your API token>"
```

Auto mode tries local execution. For Biohub Platform execution, use the documented client token argument:

```bash
python scripts/predict_esmfold2.py --fasta sequences/example.fasta --out pdb/ --results results/ --backend biohub --token "<your API token>"
```

If the ESMFold2 runtime is unavailable, the script prints:

```text
ESMFold2 runtime is not installed. Use Biohub/esm official installation instructions or run the Colab tutorial.
```

## Run Batch Prediction

```bash
python scripts/batch_predict.py --sequences sequences --out pdb --results results --backend auto --allow-long
```

The batch script continues when one FASTA fails and writes `results/batch_summary.csv`.

## View PDB/CIF Files

Print viewer suggestions and create an HTML index:

```bash
python scripts/view_result.py --pdb-dir pdb --results-dir results
```

Viewer options:

- Mol* Viewer: https://molstar.org/viewer/
- PyMOL: `pymol pdb/example.cif`
- ChimeraX: `chimerax pdb/example.cif`

Mol* in a browser may block direct local file loading. If needed, start a local server:

```bash
python -m http.server 8000
```

Then open `http://localhost:8000/results/view_results.html`.

## Google Colab

Use the official Biohub notebook:

https://colab.research.google.com/github/biohub/esm/blob/main/cookbook/tutorials/esmfold2.ipynb

Upload your FASTA from `sequences/`, run the notebook on a GPU runtime, then download the `.cif` or `.pdb` output into this repo's `pdb/` directory and metadata into `results/`.

## Modal Fallback

Modal's official example installs Biohub `esm` from GitHub, caches model weights in a Modal volume, and runs ESMFold2 on a serverless GPU:

https://modal.com/docs/examples/esmfold2

Follow Modal setup:

```bash
pip install modal
modal setup
```

Then adapt the official Modal example to read sequences from this repository.

## Phone Workflow

Edit FASTA on phone:

```bash
cd protein-ai
nano sequences/example.fasta
python scripts/validate_fasta.py
```

Commit to GitHub:

```bash
git add sequences/example.fasta
git commit -m "Add protein FASTA"
git push
```

Run prediction on Colab/GPU server:

```bash
# Open the official Colab tutorial, select a GPU runtime, and upload sequences/example.fasta.
```

Download PDB/CIF result:

```bash
# Save the generated .cif or .pdb into pdb/
# Save JSON or CSV metadata into results/
git add pdb/ results/
git commit -m "Add ESMFold2 prediction results"
git push
```

## Create GitHub Repository

```bash
git init
git add .
git commit -m "Initial ESMFold2 protein prediction pipeline"
git remote add origin https://github.com/USERNAME/protein-ai.git
git push -u origin main
```

## Notes

- GitHub Actions intentionally does not run full ESMFold2 inference on CPU.
- Long sequences can be expensive. The prediction script warns for long inputs and requires `--allow-long` above the configured threshold.
- Outputs should be experimentally validated and are not intended for clinical decisions.
