# ABL EMG Processing

8채널 surface EMG 데이터를 MATLAB `.mat` 파일에서 불러와 GUI로 전처리, MVIC 정규화, 구간 선택, 결과 저장까지 수행하는 Python 프로그램입니다.

## 주요 기능

- Trial `.mat` 파일 선택
- EMG 1-8 채널별 분석 여부 체크
- 채널별 MVIC `.mat` 파일 선택
- Trial 분석 구간을 그래프에서 드래그로 선택
- MVIC 분석 구간도 채널별 그래프에서 드래그로 선택
- 처리 설정 저장/불러오기
- 채널별 전처리 결과를 Excel과 PNG로 저장
- 전체 처리 조건과 MVIC 결과 voltage를 보고서로 저장

## 처리 과정

프로그램은 MATLAB 코드의 흐름을 참고해서 만들었습니다.

기본 처리 순서는 다음과 같습니다.

```text
raw EMG
→ baseline removal
→ Hampel spike removal
→ artifact interpolation
→ bandpass filtering
→ full-wave rectification
→ RMS
→ MVIC normalization
```

각 단계 설명:

- `baseline removal`: `scipy.signal.detrend`로 DC offset과 선형 drift를 제거합니다.
- `Hampel spike removal`: 주변 window의 median/MAD 기준으로 순간적으로 튀는 spike를 찾아 rolling median 값으로 대체합니다.
- `artifact interpolation`: 전체 신호 기준 MAD threshold를 넘는 큰 artifact 구간을 찾고, padding 구간까지 포함해서 선형 보간합니다.
- `bandpass filtering`: 4차 Butterworth bandpass filter를 zero-phase 방식으로 적용합니다.
- `rectification`: full-wave rectification, 즉 절댓값 처리를 합니다.
- `RMS`: moving RMS envelope를 계산합니다.
- `MVIC normalization`: 선택한 MVIC 구간의 mean RMS voltage로 trial RMS를 나눕니다.

## 기본 처리 설정

- Bandpass low cutoff: `10 Hz`
- Bandpass high cutoff: `450 Hz`
- Trial RMS window: `55 ms`
- MVIC RMS window: `55 ms`
- Hampel spike removal: ON
- Hampel window: `20 ms`
- Hampel threshold: `4 MAD`
- Artifact interpolation: ON
- Artifact threshold: `8 MAD`
- Artifact padding: `5 ms`

모든 값은 GUI에서 직접 수정할 수 있습니다.

## MATLAB 코드와의 관계

이 프로그램은 `matlab/` 폴더의 기존 MATLAB 코드를 참고했습니다.

참고한 MATLAB 처리 흐름:

- `detrend`
- `butter(4, [low high] / fnyq, 'bandpass')`
- `filtfilt`
- `abs`
- `sqrt(movmean(signal.^2, window))`
- MVIC mean RMS 기반 normalization

Python 구현에서는 다음을 보완했습니다.

- `.mat` 내부 `Analog` 구조에서 `EMG 1`부터 `EMG 8` 라벨을 자동으로 찾아 읽습니다.
- MATLAB 코드의 `fs = 2000` 고정 대신 파일 안의 실제 EMG sampling frequency를 사용합니다.
- 각 채널별로 필터링이 정상 적용되도록 구현했습니다.
- spike/artifact 제거 옵션을 GUI에서 조절할 수 있게 추가했습니다.
- Trial과 MVIC 각각 그래프에서 구간을 선택할 수 있게 했습니다.

## 설치 방법

### 1. Python 환경 준비

권장 Python 버전은 `3.10` 이상입니다.

Conda 환경을 사용하는 경우:

```powershell
conda create -n emg_processing python=3.10 -y
conda activate emg_processing
```

### 2. 필요한 패키지 설치

프로젝트 폴더에서 실행합니다.

```powershell
pip install -r requirements.txt
```

필요한 주요 패키지:

- `numpy`
- `scipy`
- `pandas`
- `openpyxl`
- `matplotlib`

## 실행 방법

Windows에서는 아래 파일을 더블클릭하면 됩니다.

```text
run_emg_gui.bat
```

또는 PowerShell에서 직접 실행할 수 있습니다.

```powershell
python emg_gui.py
```

현재 개발 PC에서는 `fallpose` conda 환경이 있으면 `run_emg_gui.bat`가 해당 환경의 Python을 우선 사용합니다. 다른 PC에서는 `requirements.txt` 설치 후 일반 Python으로 실행하면 됩니다.

## 사용 방법

1. `Trial` 파일을 선택합니다.
   - 예: `Data/raw/S1/HWS_Stand.mat`

2. 분석할 EMG 채널을 선택합니다.
   - `EMG 1`부터 `EMG 8`까지 개별 체크 가능합니다.

3. 각 채널의 MVIC 파일을 선택합니다.
   - 채널별로 다른 MVIC 파일을 지정할 수 있습니다.
   - 같은 MVIC 파일을 여러 채널에 적용할 수도 있습니다.

4. Trial 분석 구간을 설정합니다.
   - `그래프에서 구간 설정` 버튼을 누릅니다.
   - 그래프에서 시작점부터 끝점까지 드래그합니다.
   - `Apply`를 누르면 구간이 저장됩니다.

5. MVIC 구간을 설정합니다.
   - 각 EMG 채널 줄의 `Range` 버튼을 누릅니다.
   - MVIC 그래프에서 분석할 구간을 드래그합니다.
   - `Apply`를 누르면 해당 채널의 MVIC 구간이 저장됩니다.

6. 처리 설정을 확인합니다.
   - bandpass Hz
   - RMS window
   - Hampel threshold
   - artifact threshold
   - artifact padding

7. `처리 실행` 버튼을 누릅니다.

8. Output 폴더에서 결과를 확인합니다.

## 설정 저장/불러오기

GUI 상단의 버튼을 사용합니다.

- `Save settings`: 현재 EMG 채널 선택, MVIC 파일, MVIC 구간, 처리 설정을 JSON으로 저장합니다.
- `Load settings`: 저장된 JSON 설정을 다시 불러옵니다.

설정 파일에는 Trial 파일 경로는 저장하지 않습니다. 설정을 불러온 뒤 Trial 파일은 새로 선택하면 됩니다.

## 출력 결과

처리 실행 시 output 폴더 안에 실행 시각이 포함된 폴더가 생성됩니다.

예:

```text
Data/processed/HWS_Stand_20260529_013000/
```

전체 결과:

- `processing_report.txt`
- `MVIC_result_voltage.xlsx`

채널별 결과:

```text
EMG_1/
  baseline_removed.xlsx
  baseline_removed.png
  spike_removed.xlsx
  spike_removed.png
  artifact_removed.xlsx
  artifact_removed.png
  filtered.xlsx
  filtered.png
  rectified.xlsx
  rectified.png
  rms.xlsx
  rms.png
  normalized_rms.xlsx
  normalized_rms.png
  summary.xlsx
```

`normalized_rms`는 MVIC 파일이 선택되고 MVIC result voltage가 계산된 경우에만 생성됩니다.

## 결과 보고서 내용

`processing_report.txt`에는 다음 정보가 기록됩니다.

- Trial 파일 경로
- sampling frequency
- 선택한 Trial 구간
- 처리 파이프라인
- bandpass cutoff
- RMS window
- Hampel 설정
- artifact interpolation 설정
- 채널별 MVIC 파일
- 채널별 MVIC 구간
- 채널별 MVIC result voltage
- spike/artifact 처리 샘플 개수

`MVIC_result_voltage.xlsx`에는 채널별 MVIC 결과가 표로 저장됩니다.

## Spike와 artifact 설정 기준

Bandpass filtering은 주파수 대역 밖의 성분을 줄이는 방법입니다. 하지만 spike나 motion artifact가 10-450 Hz 대역 안의 성분을 포함하면 bandpass만으로 완전히 제거되지 않을 수 있습니다.

그래서 이 프로그램은 두 가지 옵션을 제공합니다.

### Hampel spike removal

짧고 날카로운 spike를 제거하는 용도입니다.

- threshold를 낮추면 더 많이 제거합니다.
- threshold를 높이면 덜 제거합니다.
- 기본값은 `4 MAD`입니다.

### Artifact interpolation

Hampel로 잡히지 않는 큰 artifact 구간을 보간하는 용도입니다.

- `Artifact threshold`: 얼마나 큰 값을 artifact로 볼지 결정합니다.
- `Artifact padding`: artifact 주변을 얼마나 넓게 같이 보간할지 결정합니다.

권장 시작값:

- `Artifact threshold = 8`
- `Artifact padding = 5 ms`

너무 많이 깎이면 threshold를 `10-12`로 올리거나 padding을 줄입니다. artifact가 남으면 threshold를 `6` 정도로 낮춥니다.

## 주의사항

- 원자료 `.mat` 파일과 처리 결과는 GitHub에 올리지 않도록 `.gitignore`에 제외했습니다.
- spike/artifact 제거는 자동 QC 도구입니다. 결과 PNG를 확인해서 실제 근활성 peak가 과도하게 깎이지 않았는지 검토해야 합니다.
- 논문/보고서에 사용할 때는 사용한 cutoff, RMS window, Hampel threshold, artifact threshold, padding 값을 반드시 기록해야 합니다.

## 프로젝트 구조

```text
.
├── emg_gui.py
├── run_emg_gui.bat
├── requirements.txt
├── emg_processing.md
├── matlab/
│   ├── MVIC_result_nospike.m
│   └── Normalized_EMG_nospike.m
└── Data/
    ├── raw/        # GitHub 업로드 제외
    └── processed/  # GitHub 업로드 제외
```

## 라이선스

연구실 내부 분석용으로 제작되었습니다. 외부 공개 시 데이터 파일은 포함하지 마세요.
