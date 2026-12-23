# plateau-junction-half-vortex

자기장 아래 삼각격자 Heisenberg 반강자성체에서 ℤ₃ 도메인벽의 접합이 갖는 반정수 소용돌이에 대한 해석과 소규모 계산 자료. 본 논문 "공선–비공선 전이에서 위상 결함의 대응"(저장소 [collinear-noncollinear-defect-correspondence](https://github.com/cywon-commits/collinear-noncollinear-defect-correspondence))의 동반 논문이다.

시작 문서(연구 질문, 가설 H1–H6, 방향): https://claude.ai/artifact/AhswsuaFwhY4zJcYTERzhC

## 핵심 주장 (후보)

1. 세 ℤ₃ 도메인이 만나는 접합은 V 상에서 반정수 소용돌이를 갖고 Y 상에서는 갖지 않는다. 접합 둘레에서 횡 사중극자 Φ₂ = Σ(S⁺)² 의 감김은 바닥 다양체의 U(1) 다발의 Euler 수 e 와 홀짝이 같고, e 는 M = h/3J < 1 에서 −2 (RP³), M > 1 에서 +1 (S³) 이다.
2. V 상에서는 접합이 반정수 소용돌이를 달고 있어 ℤ₃ 벽의 증식과 U(1) 소용돌이 풀림이 한 전이로 묶인다. (가설)
3. 일반 N 부격자: 반정수 소용돌이는 벽 순환의 평면 링크 공간 올림이 거울상에서 끝날 때 생긴다. N = 4 의 3:1 상에서는 세 벽의 접합이 이에 해당하고, 2:2 상에서는 강제되지 않는다.

## 결과

모형은 H = J Σ S·S − b Σ (S·S)² − h Σ Sᶻ (삼각격자, J = 1, 기본 b = 0.05). 계산은 모두 T = 0 의 에너지 완화다. 등급: [증명] / [수치확인] / [추측].

| 결과 | 내용 | 등급 | 자료 |
| --- | --- | --- | --- |
| 접합 규칙 | 2πw + 3α ≡ 0 (mod 2π), 공면 벽이면 α ∈ {0, π} | [증명, 공면 벽 가정] | notes/gluing-angle-and-y-junction.md |
| Euler 수 | Φ₂ 의 감김 ≡ e·deg(γ) (mod 2), 3α ≡ πe | [증명] | notes/euler-class-and-n4-rule.md 2절 |
| 링크 공간 | 거울상이 같은 고리에 있는 것은 M > 1 뿐 | [수치확인] | scripts/linkage_trace_n3.py |
| 곡률 적분 | 한 반구의 선속 −2π (M < 1), +π (M > 1) | [수치확인] | scripts/euler_flux.py |
| 직선 벽 | α_Y = 0.000°, α_V = ±180.000° (벽 방향 0°, 90°, 20°) | [수치확인] | scripts/chk_wall.py |
| 벽의 공면성 | 비공면 잡음에서 완화해도 공면, 헤시안의 면외 부문 양수 (b = 0.02–0.1) | [수치확인, a₁ + a₂ 방향] | scripts/wall_stability.py, wall_hessian.py |
| V 접합 | 감김 −1/2 | [수치확인] | data/s2_V0.pkl, s2_V2.pkl |
| Y 접합 | 감김 0, 정수 소용돌이가 붙잡힌 준안정 상태는 +0.53J | [수치확인] | data/s2_Y1.pkl, s2_Y2.pkl |
| Y 접합의 무늬 | 세 벽의 위상이 (Δ, Δ, −2Δ), Δ″ = Δ/(ℓr), ℓ = 37.3, 37.9 (L = 96), 40.6 (L = 192) | [수치확인], 코어 기제는 [추측] | scripts/y_junction_twist_profile.py |
| N = 4 의 위상 | χ(P₀) = −6 (M < 2), +2 (M > 2), 양쪽 모두 연결 | [수치확인] | scripts/linkage_topology.py |
| N = 4 의 벽 | 3:1 상: 부호 반전 벽이 가장 가벼움. 2:2 상: 두 종류가 축퇴 | [수치확인, b ≪ J 공면 경로] | scripts/n4_wall_tensions.py |
| V 쪽 유효 이론 | (χ, φ) 토러스를 (χ+π, φ+π) 로 묶은 T²/ℤ₂: ℤ₃ 벽이 반정수 소용돌이의 π 끈 | [증명] | notes/v-side-phase-diagram.md |
| 맨 강성 | ρ_χ = (ℓ/2π)²/(2√3), ρ_s = Σsin²θ/(2√3); r = ρ_s/ρ_χ 는 고원 끝 0 → 포화 1 | [수치확인] | scripts/v_side_stiffness.py, v_side_phase_diagram.py |
| V 쪽 상도표 | r < 1/4: V→Π→P, 1/4–7/9: 단일 전이, > 7/9: V→D→P (맨 값 h = 4.21, 7.18) | [유도, 가우스 근사] | figures/fig_v_side_phase_diagram.png |
| 몬테카를로 (h = 4, 5, 6) | 1/η_P + 1/η_Q = 3.4–3.7 (예측 4), η_⊥ = (η_P+η_Q)/4 는 1% 안, ρ_s/T_c = 0.84–1.24 > 2/π | [수치확인, L ≤ 96] | src/mc_triangular_field.c, scripts/mc_summary.py, figures/fig_mc_v_side.png |
| 다중임계점 (과제 A) | h = 3.3 에 Π 창 (T_BKT ≤ 0.270 < T_P = 0.312), h = 4 에는 없음; ρ_s(144)/T_P 가 2/π 를 지나는 h* ≈ 3.7 | [수치확인, L ≤ 144] | scripts/mc_multicritical.py, figures/fig_mc_multicritical.png |
| 떠 있는 상 D (과제 B) | h = 6, 7 에서 ξ_P/L 이 T_c 의 10–13% 구간에서 L = 96–192 에 무관; C₃ 교차와 ξ_P/L 교차는 0–0.009 안에서 함께 내려감; h = 8 은 평형화 부족 | [판정 불가] (평탄 구간은 [수치확인]) | scripts/mc_floating.py, figures/fig_mc_floating.png |
| ρ_s 외삽 (과제 C) | ρ_s/T_c (L → ∞, WM 꼴) = 0.70, 0.95, 1.02 (h = 4, 5, 6), 2/(πη_Q) 와 1σ 안 | [수치확인, 외삽식 의존] | scripts/mc_multicritical.py |
| Y 쪽 대조 (h = 2) | Potts T_P = 0.367 과 BKT (ρ_s/T = 2/π, T = 0.140) 가 분리; BKT 에서 η_Q = 1.05(9), η_P = 0.000(2) | [수치확인, L ≤ 96] | scripts/mc_y_control.py, notes/v-side-phase-diagram.md 7.5절 |
| 접합의 Φ₂ 감김 | 수렴한 접합에서 V: −1 (반지름 8–32), Y: 0, 준안정 Y: 2 | [수치확인] | scripts/junction_phi2_winding.py |
| 접합 코어 | 비공면 (반지름 약 8 안에서 \|χ\| ~ 0.1–1). X ≅ S³ 라 M > 1 의 반정수 소용돌이는 특이 코어가 없음 | [수치확인] | 위와 같음 |
| 벽의 공면성, 둘째 방향 | a₁ 방향으로 균일한 벽도 공면, 최소가 α = 0 (Y), π (V) | [수치확인] | scripts/wall_a1_direction.py |

## 진행 중인 작업 의뢰

- [requests/mc-followup-for-claude-code.md](requests/mc-followup-for-claude-code.md): 다중임계점 (h ≈ 3.3–4) 과 떠 있는 상 D (h = 6–8) 의 몬테카를로 후속 측정. 실행 완료, 결과는 notes/v-side-phase-diagram.md 7.1–7.3절.

## 폴더

- `src/s2_triangular.py` 삼각격자 Heisenberg + 쌍이차 + 자기장 모형과 완화
- `scripts/` 실행 스크립트 (난수 시드는 스크립트 안에 고정)
- `figures/` 그림 스크립트와 출력
- `data/` 몬테카를로 블록 평균, 완화된 접합 배위, 유도 표. 파일별 내용·열·만든 스크립트와 그림·표 대응은 [data/README.md](data/README.md)
- `tests/` 위상 진술의 빠른 확인
- `notes/` 해석 유도
- `manuscript/` 원고: `outline.md` (핵심 문장, 주장 목록, 그림 계획), `main.tex` (REVTeX 4.2, PRB), `refs.bib` (Crossref 로 확인한 항목만), `CHANGES.md`
- `requests/` Claude Code 등에 맡기는 작업 의뢰서

## 본 논문 저장소에서 옮긴 것

collinear-noncollinear-defect-correspondence 의 커밋 `ed2992e` 에서 복사했다. 원본은 그 저장소에 남아 있다.

- `src/s2_triangular.py`
- `scripts/s2_run.py`, `s2_cont.py`, `s2_contY.py`, `s2_wall.py`, `chk_wall.py`, `chk_Y.py`, `y_junction_large.py`, `y_junction_lbfgs.py`, `y_junction_twist_profile.py`
- `data/s2.pkl`, `s2_V0.pkl`, `s2_V2.pkl`, `s2_Y1.pkl`, `s2_Y2.pkl`, `s2_Yuni.pkl`, `s2_Yuni_L192.pkl`
- `figures/fig4.py`, `fig4_plateau_Y_V_junction.png`
- `notes/gluing-angle-and-y-junction.md` (`notes/analytic-derivations.md` 5–6절)

벽 비틀림 그림(본 논문 저장소의 `figures/fig7.py` (d))은 다른 모듈에 기대므로 옮기지 않았다.

## 재현

```bash
# 원고 그림 (manuscript/figures/ 에 PDF 로 저장, 각 수 초; fig3 은 약 50초)
for f in fig1_model fig2_junction fig3_flux fig4_sequence fig5_mc fig6_window; do python figures/$f.py; done
python scripts/make_table2.py                   # 원고 Table II → data/table2_mc_summary.csv

pytest tests/                                   # 링크 공간과 곡률 적분, 몇 초

# 위상과 Euler 수 (현재 폴더 무관)
python scripts/linkage_trace_n3.py              # N = 3 링크 곡선 추적
python scripts/euler_flux.py                    # 반구의 곡률 적분
python scripts/linkage_topology.py              # N = 4, 5 의 성분과 χ (수 분)
python scripts/wall_stability.py                # 비공면 잡음에서 벽 완화, α 훑기
python scripts/wall_hessian.py                  # 벽의 헤시안, h 와 b 훑기
python scripts/n4_wall_tensions.py              # N = 4 바닥 상태와 벽 장력 (수 분)
python scripts/v_side_phase_diagram.py          # 맨 강성과 r(h), data/v_side_bare_stiffness.npy (약 3분)
python figures/fig_v_side_phase_diagram.py      # V 쪽 해석적 상도표 그림
gcc -O3 -march=native -o mc src/mc_triangular_field.c -lm
cat data/fine_jobs.txt | xargs -P 2 -L 1 sh -c './mc $0 $1 $2 $3 $4 $5 $6' > fine.dat   # 2코어 약 20분
python scripts/mc_summary.py data/mc_fine.dat figures
scripts/run_jobs.sh data/multicritical_jobs.txt data/mc_multicritical.dat 4   # 과제 A, 4코어 약 50분
RANDOM_OUT=data/mc_floating.dat VSTART_OUT=data/mc_floating_vstart.dat scripts/run_split.sh data/floating_jobs.txt -split 4   # 과제 B, 4코어 약 6시간
python scripts/mc_multicritical.py; python scripts/mc_floating.py

# 격자 접합 (입출력 파일이 현재 폴더 기준이므로 data/ 에서 실행)
cd data
python ../scripts/s2_run.py                     # s2.pkl (접합, 약 15분)
python ../scripts/s2_cont.py 0; python ../scripts/s2_cont.py 2      # V 접합 수렴
python ../scripts/s2_contY.py 1; python ../scripts/s2_contY.py 2    # Y 접합 수렴
python ../figures/fig4.py                       # fig4
python ../scripts/s2_wall.py                    # 직선 벽: 공유 부격자의 반전
python ../scripts/chk_wall.py                   # 접착각 α
python ../scripts/chk_Y.py                      # Y 접합 위상 무늬
python ../scripts/y_junction_large.py           # L = 192
python ../scripts/y_junction_twist_profile.py   # 벽 통로 모형 맞춤
```

필요한 패키지: numpy, scipy, matplotlib, pytest.

## 한계

- 벽의 공면성은 한 방향의 직선 벽에서만 확인했다. 접합 코어는 확인하지 않았다.
- N = 4 의 벽 장력은 b ≪ J 극한의 공면 경로에서 계산했다. 실제 격자의 계산은 없다.
- 유한온도 계산은 없다. 주장 2 는 가설이다.
- 선행 연구는 원문 확인 전이다 (notes/euler-class-and-n4-rule.md 7절).
