# AERO LAB 3D — 3D 풍동 실험 시뮬레이션

별도 백엔드 서버 없이 브라우저의 WebGL2와 클라이언트 측 3D CFD 솔버로 동작하는 **고동시성 정적 3D 풍동 시뮬레이션**입니다.

![AERO LAB 3D Hero](./screenshots/01_hero_gt_sportscar_red.png)

## 주요 기능

- **실사 무료 3D 모델 (스포츠카 · 비행기) & 공력 벤치마크**: 오픈소스 **Car Concept (168,668 삼각형 실사 3D GLB)** 및 **Avanti S Jet 비행기 (108,611 삼각형 실사 3D GLB)** 기본 탑재 + 공력 검증용 기준 모델(**Ahmed Body 25°**, NACA 2412 에어포일, 표준 구체)
- **사용자 3D 모델 업로드 & 메시 자동 보정**: `.glb`, `.gltf`, `.obj`, `.stl` (Binary/ASCII, 최대 50MB 안전 가드), glTF 재질 자동 PBR 분류, 실제 CAD 단위(`자동`/`m`/`cm`/`mm`) 지원, 반전된 법선/와인딩 자동 감지·복구
- **고디테일 GGX 클리어코트 PBR 그래픽**: 천장 LED 소프트박스 스튜디오 반사(IBL), 5종 차체/동체 페인트 실시간 전환, 2×2 트윌 카본 직조 질감, 틴티드 캐노피·유리 반사, 백라이트 허니콤 풍동 입구, 광택 에폭시 반사 바닥
- **이중 CFD 솔버 엔진 (1단계 공력 정밀화 + 2.5단계 Bouzidi 3D LBM-LES 실제 유체 해석)**:
  - **실시간 하이브리드 (3D 포텐셜 + VLM 양력선 + 점성후류)**: 전 삼각형 무손실 2D YZ/XZ 투영 면적($A_\text{front}$ vs 항공기 주익 면적 $S_\text{ref}$·가로세로비 $AR$·MAC), 프란틀 유한익 순환·유도항력($C_{D,i}$)·실속·Wieselsberger 지면효과, 프란틀–글라우어트 마하수($M$) 압축성 보정, **ISA 표준대기(고도 0~12,000 m · 기온 -55~+45 °C · Sutherland 동점성계수 $\nu(T)$ · 음속 $a(T)$)**, **유입 난류 강도($I_\infty$) 천이 상관식**, 잔차 기반 적응 수렴 및 질량보존 오차($\nabla\cdot\mathbf{u}$)
  - **실제 3D D3Q19 Bouzidi-TRT-LES CFD ([lbm-solver.js](./lbm-solver.js))**: **WebGPU Compute Shader (`96×36×54`, 186,624 격자)** 및 자동 **CPU D3Q19 폴백 (`52×20×30`)** — Two-Relaxation-Time($\Lambda=1/4$) + Smagorinsky LES + **Bouzidi 서브복셀 곡면 경계 보간**, **합성 유입 난류 그리드($I_\infty$)**, Ladd 운동량 교환법, **비정상 후류 FFT / 스트루할 수($St$, Hz)** 및 시간평균 변동폭($\pm\sigma$)
  - 롤링 로드(이동 바닥) vs 고정 바닥 1/7승 경계층 물리 분리, $Re$ 종속 마찰 계수 $C_f(Re)$, Maskell/Mercker 폐색 보정
- **정밀 풍동 계측·검증(V&V) 및 공학 분석 탭**:
  - **2D 후류 전압손실 피토 레이크 (YZ 단면)**: 후방 단면 $C_{p,t}(y, z)$ 히트맵 및 Jones 후류 적분 항력 **$C_d(\text{wake})$** 교차 검증
  - **2D 에어로 맵 (`피치 × 지상고` 20점 등고선 매트릭스)**: $C_d$ / $C_L$ / 전륜 밸런스(`F%`) 실시간 전환 및 Map CSV 내보내기
  - **3D 클릭 다중 압력 탭 배열 (`#1~#8`)**: 3D 모델 표면을 직접 클릭해 압력 탭 부착(정확한 Ray-Triangle 피킹), 각 지점의 $C_p$, $\Delta P\text{ (Pa)}$, 국소 유속, 부착/박리 판정 실시간 갱신 및 Tap CSV 내보내기
  - **실험 기록 매트릭스 (Run Log `#1~#8`)**: 모델·속도·고도·피치·솔버를 바꿔가며 최대 8개 Run 누적 기록, Run `#1` 대비 $\Delta C_d$ 비교 및 CSV 내보내기
  - **자동 파라메트릭 스윕 & Polar 차트**: 받음각($-6^\circ\sim+12^\circ$) $C_L\text{–}C_D$ 극선·최대 양항비($L/D$), 요각($0^\circ\sim20^\circ$) **SAE J1252 풍평균 항력($C_{d,\text{WA}}$)** 및 Polar CSV 내보내기
  - **가상 3D 피토관 프로브**: 임의 좌표 $(x, y, z)$의 국소 유속, 정압($C_p$), **전압 손실($C_{p,t}$)**, 난류 강도 실시간 계측
  - **문헌 실측 $C_p$ 오버레이 & RMSE**: Ahmed 1984($25^\circ$) / NACA 2412 실측 압력 분포 점선 오버레이
  - **6분력 모멘트($C_M, C_n, C_l$)**, 전/후 공력 밸런스, **3D CoP 마커**, 4구간 항력 분해, **A/B 스냅샷 비교**, **CSV / JSON 공학 리포트**
- **3A단계 실무 설계 반복 & 실치수 공학 스위트 (Industrial Design-Iteration Suite)**:
  - **1:1 실치수 물리 모드 (`Fit Tunnel` vs `True 1:1`)**: 소형 드론부터 대형 항공기·트럭까지 풍동 시험부 격자 해상도는 최적 범위로 유지하면서 실제 물리 치수(`m`/`cm`/`mm` × 스케일)의 **정확한 레이놀즈 수($Re$), $C_f(Re)$, 투영 면적($A_\text{front}/S_\text{ref}$), 실제 항력·양력(N)** 을 1:1 물리 계산
  - **파트별 공력 기여도 분해 & 인터랙티브 On/Off 토글**: GLB/OBJ(`o`/`g`/`usemtl`) 파트·재질 그룹별 $\Delta C_d$, 항력(N), 점유율(%) 자동 분해 및 체크박스 클릭으로 특정 파트를 **3D 형상과 CFD 복셀·힘 적분에서 즉시 제거/복원**하는 가상 설계 변경(A/B 트레이드오프) 테스트
  - **3D A/B 표면 압력 차이 히트맵 ($\Delta C_p = C_{p,B} - C_{p,A}$)**: 기준(A) 스냅샷의 3D 표면 $C_p$ 필드를 저장하고 형상·받음각·파트 변경 후 **파랑(압력 감소) ↔ 슬레이트(무변화) ↔ 진홍(압력 상승)** 발산 컬러맵 및 `RMS / ±Peak ΔCp` 지표 실시간 표시
  - **물리 유효성 자동 진단 배지**: 폐색률(Blockage), 압축성 마하수($Ma$), 질량보존 오차($\nabla\cdot\mathbf{u}$), 메시 밀폐성(Watertight/Open Shell) 및 1:1 실치수 배율을 실시간 컬러 배지로 자동 진단
- **3B단계 파라메트릭 에어로 킷 · 단면 벡터장 · 배치 테스트 · PDF 리포트 (Production Workflow Suite)**:
  - **파라메트릭 볼트온 에어로 킷 (실제 3D 형상 + CFD 커플링)**: 2×2 카본 파이버 **리어 GT 윙(역캠버 에어포일·엔드플레이트·스완넥 파일런, 받음각/높이 조절)**, **프론트 스플리터 & 카나드(돌출량 조절)**, **리어 벤추리 디퓨저 & 스트레이크(경사각 조절)** 를 실시간 장착하여 복셀·표면 $C_p$·파트별 분해·3D $\Delta C_p$ 에 즉시 반영
  - **2D 단면 속도 벡터장 오버레이**: 종단면(`Long. Z`) · 수평면(`Horiz. Y`) · 후류 단면(`Wake X`) 슬라이스 위에 단면 접선 투영 2D 유속 화살표(기류 방향 및 후류 와류 스월) 실시간 표시
  - **자동화 다중 조건 배치 테스트 매트릭스 (Batch Test Matrix)**: 원클릭 산업 시험 프로토콜 — **고속도로 시험 (6점: 속도 × 요각)**, **비행 포락선 (6점: ISA 고도 × 받음각)**, **에어로 킷 A/B 매트릭스 (4점: Base → +Wing → +Splitter → +Full Kit)** 자동 수행, 최적 조건 요약 및 Batch CSV 내보내기
  - **원클릭 공학 풍동 시험 성적서 (PDF / Print)**: 라이브 3D WebGL 뷰포트 고해상도 스냅샷, 핵심 공력 KPI 타일, 물리 유효성 진단 배지, 시험 조건·6분력 표, 파트별 공력 분해, 다중 중첩 중심선 $C_p$ & 후류 피토 레이크 플롯, 배치 매트릭스·격자 수렴(GCI)·압력 탭·Run Log를 인쇄/PDF 최적화 독립 HTML 보고서로 즉시 출력
- **3C단계 고정밀 계측 · 격자 수렴(GCI) · 워크스페이스 스위트 (High-Precision CFD & Session Suite)**:
  - **다중 조건 중심선 $C_p$ 중첩 차트 (A/B/C Overlay)**: 최대 3개 기준 조건(`Pin A/B/C`)의 중심선 압력 분포를 실시간 $C_p$ 곡선과 한 차트에 중첩 비교하고 `RMS ΔCp vs A` 지표 및 PDF 시험 성적서 자동 반영
  - **3D 스모크 레이크 정밀 배치 & 와류 집중 모드 (`Vortex`)**: `Vertical / Horizontal / 3D Matrix / Vortex` 4종 시드 패턴과 **높이(Y) · 폭(Span) · 횡방향 오프셋(Z)** 독립 제어로 윙팁·엔드플레이트·A필러 와류 집중 가시화
  - **3D LBM-LES 격자 해상도 프리셋 (`Coarse / Standard / Fine`) & Roache 격자 독립성 검증(GCI)**: WebGPU 최대 `124×46×70` (399,280 셀) / CPU 최대 `64×24×38` 해상도 전환 및 원클릭 2단계 격자 수렴 검증(`GCI %`, Richardson 외삽 $C_d^*$)
  - **풍동 워크스페이스 세션 저장·불러오기 (`.aero.json`)**: 모델·유동·ISA 대기·에어로 킷·레이크·고정 $C_p$ 프로파일·배치 매트릭스·Run Log·GCI 결과를 통째로 저장하고 팀 간 공유·복원
- **다국어 UI (English 기본 / 한국어 즉시 전환)**: [i18n.js](./i18n.js) 기반 실시간 한·영 전환 버튼(`한국어` / `EN`), `localStorage` 저장 및 `?lang=en|ko` URL 파라미터 지원
- **3D 풍동 시각화**: **3D A/B 표면 $\Delta C_p$ 발산 히트맵**, **2D 단면 속도 벡터장 오버레이**, **UV 형광 표면 오일플로우(LIC 벽면 전단 유선 · 붉은 박리선)**, **3D Q-기준 와류 코어(`Q = 0.5*(|Ω|²-|S|²)`)**, 3D 볼류메트릭 스모크 유선, 기류 파티클, 표면 압력($C_p$) 등압선 히트맵, 이동식 2D 단면 슬라이스, 3D CoP·피토관·압력 탭 핀 마커
- **다중 동시 접속 최적화**: 100% 클라이언트 독립 실행, 외부 CDN 의존성 제거([styles.css](./styles.css)), Vercel Edge CDN 캐싱([vercel.json](./vercel.json)), GPU 버퍼 해제, WebGL 컨텍스트 자동 복구, 실험 조건 URL 공유(`Share` 버튼)

## 3D 모델 출처 및 라이선스

- **기본 자동차 모델 (`models/car_concept.glb`)**: [Khronos Group glTF-Sample-Assets — Car Concept](https://github.com/KhronosGroup/glTF-Sample-Assets/tree/main/Models/CarConcept) (CC-BY-4.0: Darmstadt Graphics Group GmbH & Eric Chadwick, 원작 Sketchfab Unity Fan CC0) 외장 최적화 버전.
- **기본 비행기 모델 (`models/airplane.glb`)**: [OpenRCsimulator — Avanti S Jet](https://github.com/bultodepapas/OpenRCsimulator/tree/main/app/assets/aircraft/avanti-s-a200) (MIT License) 비행 외장 공력 최적화 버전.

## 스크린샷 갤러리 (`screenshots/`)

| 화면 | 미리보기 |
| --- | --- |
| **실사 3D 스포츠카 스튜디오 (Full HD)** | ![Hero](./screenshots/01_hero_gt_sportscar_red.png) |
| **표면 압력(Cp) 히트맵 + 2D 단면 슬라이스** | ![Cp Heatmap](./screenshots/02_surface_pressure_cp_heatmap.png) |
| **후면 와류(Wake) & 허니콤 풍동 입구** | ![Rear Wake](./screenshots/03_rear_wake_and_honeycomb.png) |
| **공학 분석 탭 (3D CoP 마커 · 6분력 · A/B 비교)** | ![Engineering Analysis](./screenshots/04_engineering_analysis_cop_ab.png) |
| **사용자 3D 모델(.glb/.obj/.stl) 업로드 & CAD 단위** | ![Custom Upload](./screenshots/05_custom_model_upload.png) |
| **라이트 스튜디오 테마** | ![Light Studio](./screenshots/06_light_studio_mode.png) |

## Vercel 배포 방법

1. [Vercel Import 페이지](https://vercel.com/new/import?s=https%3A%2F%2Fgithub.com%2FMinaryHub%2Fwind-tunnel-3d)에서 `MinaryHub/wind-tunnel-3d` 저장소를 선택하고 **Deploy**를 클릭합니다.
2. 이후 `main` 브랜치에 푸시할 때마다 Vercel이 자동으로 재배포합니다.
