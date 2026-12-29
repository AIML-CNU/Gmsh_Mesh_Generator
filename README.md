# BRL 표면 메쉬 생성기

이 저장소의 mesh generator는 `02_BRL_mesh_generator/`입니다. Gmsh로 형상(STEP)을 만들고, 여러 메쉬 설정으로 표면 삼각형 메쉬(Nastran `.nas`)를 생성한 뒤 품질을 HTML·CSV 보고서로 비교합니다. 모든 길이 단위는 m이며, MoM 해석은 사용자의 기존 코드에서 수행합니다.

## 설치·실행 (Windows)

Python 3.12 이상이 필요합니다. PowerShell에서 차례로 실행합니다.

```powershell
cd 02_BRL_mesh_generator
```

```powershell
py -m venv .venv
```

```powershell
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
```

```powershell
.\.venv\Scripts\python.exe test_stpnas_geometry.py
```

결과물은 `02_BRL_mesh_generator/output/`에 저장되며 Git에 올리지 않습니다. 파일 구성, 설정 상수, 협업 규칙은 [02_BRL_mesh_generator/README.md](02_BRL_mesh_generator/README.md)를 봅니다.

## 이전 버전

ONELAB UI와 발행 검사를 포함한 이전 구현(`brl_mesh` 패키지)은 이 버전으로 교체했습니다. 필요하면 commit `e0751da`에서 볼 수 있습니다.
