# Gmsh STEP → NAS 메쉬 생성·평가

Gmsh로 형상을 만들고(STEP), 여러 메쉬 설정으로 표면 삼각형 메쉬(Nastran `.nas`)를 생성한 뒤,
품질을 HTML·CSV 보고서로 비교합니다. 모든 길이 단위는 m입니다.

## 파일 구성

| 파일 | 하는 일 | 입력 → 출력 |
|---|---|---|
| `make_geometry.py` | 판·구·정육면체·이면각·원기둥 CAD 생성 | 치수 → `.step` |
| `tessellate_step.py` | 메쉬 설정 조합마다 메쉬 생성, 미리보기 | `.step` → `.nas` 여러 개 |
| `evaluate_nas.py` | 메쉬 품질·연결 상태 평가 | `.nas` → `_report.html`, `.csv` |
| `test_stpnas_geometry.py` | **실행 파일.** 위 세 단계를 순서대로 호출 | |

결과물은 모두 `output/` 폴더에 저장되며 Git에 올리지 않습니다.

## 처음 한 번: 환경 만들기 (Windows)

1. [Python 3.12 이상](https://www.python.org/downloads/)과 [VS Code](https://code.visualstudio.com/) + Python 확장을 설치합니다.
2. 이 폴더에서 PowerShell을 열고 아래를 차례로 실행합니다.

```powershell
py -m venv .venv
```

```powershell
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
```

> PowerShell에서 `python`을 입력하면 Microsoft Store가 열리거나 오류가 날 수 있습니다. `py`를 사용하세요.

3. VS Code에서 `파일 → 폴더 열기`로 이 폴더를 엽니다. `.vscode/settings.json`이 `.venv`를 자동으로 선택합니다.
   (선택되지 않으면 `Ctrl+Shift+P` → **Python: Select Interpreter** → `.venv`)

## 실행

`test_stpnas_geometry.py`를 열고 **F5** 또는 오른쪽 위 ▶를 누릅니다.

- 형상: 파일 위쪽 `RADIUS`, `HEIGHT`, `OPEN_TOP`, `ROTATION_DEG`
- 메쉬 설정 조합: `tessellate_step.py` 위쪽 `SIZE_M`, `CURVATURE_ELEMENTS_PER_TURN`, `USE_EDGE_REFINEMENT`, `EDGE_SIZE_M` 등
- 미리보기 끄기: `VIEW = False`
- 이미 만든 NAS만 다시 평가: `EXISTING_NAS_GLOB = "cylinder_*.nas"`

명령줄로 개별 단계만 실행할 수도 있습니다.

```powershell
.\.venv\Scripts\python.exe make_geometry.py plate output\plate_1x1.step --length 1 --width 1
```

```powershell
.\.venv\Scripts\python.exe evaluate_nas.py output\a.nas output\b.nas --report output\mesh_report.html
```

## 협업 규칙

- 라이브러리를 추가하면 `requirements.txt`에도 적습니다.
- 생성 파일(`output/`, `.nas`, `.step`, 보고서)과 `.venv/`는 커밋하지 않습니다.
- 설정을 바꿔 공유하고 싶다면 상수 값을 바꾼 코드를 커밋하고, 결과물은 필요할 때 각자 다시 생성합니다.
