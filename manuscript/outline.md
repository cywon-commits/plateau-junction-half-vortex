# 원고 W1–W2: 핵심 문장, 주장 목록, 그림 목록, 절 개요 (2026-12-23, 확정)

작성 가이드 (APS · REVTeX) 의 W1, W2 산출물. 2026-12-23 에 저자가 제안대로 확정했다: 핵심 문장 K-A, 일반 N 은 부록, 계산 1–3 수행, PRB Regular Article. 근거는 `notes/euler-class-and-n4-rule.md`, `notes/v-side-phase-diagram.md`, `notes/prior-work-check.md`.

## W1. 이야기 고정

### 핵심 문장 후보
- **K-A (메커니즘 중심, 추천).** In a triangular Heisenberg antiferromagnet in a field, the mirror image of a coplanar three-sublattice state is its π rotation about the field. Above the one-third plateau this ties each ℤ₃ domain wall to a π phase slip, so that wall junctions carry half vortices, and the ratio of two stiffnesses decides whether ℤ₃ and U(1) order are lost in one transition or two.
- **K-B (미해결 문제 중심).** The continuous paramagnet-to-canted transition of the triangular Heisenberg antiferromagnet in a field, left unclassified by Monte Carlo studies, is an unbinding of half vortices bound to junctions of ℤ₃ domain walls; its exponents obey 1/η_P + 1/η_Q = 4.
- **K-C (위상 중심).** The one-third plateau separates ground manifolds of different topology, RP³ below and S³ above; the parity of the Euler number decides whether junctions of ℤ₃ walls carry half vortices.

추천은 K-A 다. 가장 약한 고리 (전이 순서는 가우스 근사 + 수치확인) 에 맞춰 둘째 문장의 동사는 "decides within a Coulomb-gas description, as our Monte Carlo data support" 수준으로 쓴다. K-B 는 "is" 가 [수치확인] 을 넘고, K-C 는 논문의 무게 (유한온도) 를 담지 못한다.

### 주장 목록
| 번호 | 주장 | 등급 | 견고성 | 원고에서의 자리 |
| --- | --- | --- | --- | --- |
| C1 | 바닥 다양체는 M = h/3J < 1 에서 RP³, 1 < M < 3 에서 S³. U(1) 다발의 Euler 수 −2, +1. 공면 고리의 Φ₂ 감김 ≡ e·deg (mod 2) | [증명] | 정리. 링크 추적과 곡률 적분으로 확인 | 본문 식 + 부록 증명 |
| C2 | 벽의 접착각은 Y 에서 0, V 에서 π. 세 벽의 접합은 V 에서 반정수 소용돌이, Y 에서 없음 | [증명, 공면 벽 가정] + [수치확인] | 직선 벽 세 방향, 접합 초기조건 둘. 비공면 안정성은 한 방향 | 본문 + 그림 |
| C3 | V 의 저에너지 이론은 (χ, φ) ~ (χ + π, φ + π) 로 묶인 T²/ℤ₂, Y 는 T². 연산자 Ψ_K, Ψ_K′, Φ₂, m_K^z 의 전하 | [증명] | 대칭 논증 | 본문 표 |
| C4 | 맨 강성: 링크 원의 호 길이당 강성은 1/(2√3) 로 균일. r = ρ_s/ρ_χ 는 고원 끝 0 → 포화 1 | [수치확인] | 격자 계산, 닫힌 식 | 본문 식 + 그림 |
| C5 | 쿨롱 기체에서 r 이 전이 순서를 정함 (1/4, 1/3, 7/9). 반정수 접합 전이에서 1/η_P + 1/η_Q = 4, η_⊥ = (η_P + η_Q)/4, ρ_s/T_c = 2/(πη_Q) | [유도, 가우스 근사] | 가우스 고정선 근처에서만 | 본문 식 + 그림 |
| C6 | 몬테카를로 (h = 4, 5, 6): η_⊥ = (η_P + η_Q)/4 가 1% 안, 1/η_P + 1/η_Q = 3.4–3.7, ρ_s/T_c > 2/π | [수치확인] | 첫 관계는 견고. 둘째는 1σ. 셋째는 외삽식 의존. h = 5 는 Seabra 등과 일치 | 본문 문장 + Table I, 세부는 부록 |
| C7 | 고원형 상은 h* ≈ 3.7 까지 V 위로 뻗는다 (h = 3.3 에 창, h = 4 에 없음) | [수치확인, L ≤ 144] | 창의 존재는 견고. h* 값은 L = 144 의 ρ_s 에 의존 | 본문 + 그림 |
| C8 | h = 6, 7 에서 Potts ξ/L 이 T_c 의 10–13% 구간에서 크기에 무관 | [수치확인], 해석은 [판정 불가] | 떠 있는 상인지 가를 수 없음 | 논의 한 문단 + 부록 그림 |
| C9 | 일반 N: 포화 근처 (N−1):1 상에서 홀수 접합이 반정수 소용돌이. N = 4 의 2:2 상에서는 강제되지 않음 | 기하 [증명], 벽 선택 [수치확인, N = 4, b ≪ J] | 실제 격자 계산 없음 | 짧은 절 또는 부록 (아래 질문 2) |

### 넣지 않을 것
- Y 접합의 위상 무늬와 벽 통로 모형 (기제가 추측). 후속 한 문장.
- Ising ↔ spin flop 의 스커미온 → 바이메론.
- 고원 접합의 ℤ₂ 카이랄리티 (정량 미확인).
- DMI 가 접착각을 연속값으로 만든다는 예측: 계산하지 않았으므로 논의의 [추측] 한 문장.
- h = 8 의 몬테카를로 (평형화 부족).
- 특정 물질의 맞춤. 논의에서 "자기장 둘레 U(1) 이 살아 있는 계" 라는 조건만.

### 독자와 학술지
- Physical Review B, Regular Article. 독자는 좌절 자성과 2차원 위상 전이 연구자.
- 본 논문 (공선–비공선 전이의 스커미온–소용돌이 대응) 과는 독립적으로 읽히게 쓴다. 공통점 (Euler 수 2 와 1) 은 논의의 한 문단.
- 제목 후보: "Half vortices at domain-wall junctions and the thermal transitions of the triangular Heisenberg antiferromagnet in a magnetic field"

## W2. 그림 목록과 절 개요

### 그림 목록
| 그림 | 독자가 알게 되는 것 (캡션 첫 문장 후보) | 주장 | 자리 | 상태 |
| --- | --- | --- | --- | --- |
| Fig. 1 (두 단) | The mirror image of a coplanar state is reached by sliding along the linkage circle only above the plateau, where it equals a π rotation about the field. 모형, 세 상, 링크 원 둘/하나 | 배경, C1 | 본문 | 새로 그림 |
| Fig. 2 | Three ℤ₃ walls meeting at a point wind the transverse quadrupole by π in the V phase and not at all in the Y phase. 완화된 접합의 실공간 지도와 벽의 접착각 | C2 | 본문 | 자료 있음. Φ₂ 로 다시 측정 필요 |
| Fig. 3 | The curvature flux through one chirality hemisphere jumps from −2π to +π at the plateau. 구면과 적도, 선속 대 M | C1 | 본문 | 자료 있음 |
| Fig. 4 | Heating moves the two couplings along a ray whose slope r fixes the sequence of transitions. 결합 평면의 상, r(h) | C4, C5 | 본문 | 초안 있음 (`fig_v_side_phase_diagram`) |
| Fig. 5 | At the single transition the exponents obey the half-junction relations and the stiffness exceeds the BKT value. h = 5 의 ρ_s/T, ξ_P/L, 지수 | C6 | 본문 | 자료 있음, 다시 그림 |
| Fig. 6 | The plateau-like phase extends above the V phase up to h* ≈ 3.7. h = 3.3 과 4.0 의 대비, T_P 와 T_BKT, 결과 상도표 | C7 | 본문 | 자료 있음, 다시 그림 |
| Fig. A1 | 공면 벽의 안정성 (헤시안), 링크 추적 | C2 검증 | 부록 | 자료 있음 |
| Fig. A2 | h = 4, 6 의 몬테카를로, 자기상관, ρ_s 외삽 | C6 검증 | 부록 | 자료 있음 |
| Fig. A3 | h = 6, 7 의 C₃ 와 ξ_P/L | C8 | 부록 | 자료 있음 |
| Fig. A4 | N = 4 의 벽 장력 | C9 | 부록 | 자료 있음 |
| Table I | 몬테카를로의 T_c, η_P, η_Q, η_⊥, 관계식, ρ_s/T_c, Seabra 등의 값 | C6, C7 | 본문 | |
| Table II | 연산자와 전하 (U(1), ℤ₃), 결함과 스케일 차원 | C3, C5 | 본문 | |

본문 그림 6개. 모든 그림은 공통 스타일 파일 (`figures/style.py`, 그림·표 점검 가이드 P3) 로 최종 폭에서 다시 그린다.

### 절별 핵심 문장
- **I. Introduction.** 질문: 이산 대칭과 연속 대칭이 함께 깨진 2차원 상에서 두 질서는 따로 녹는가 함께 녹는가. 계: 자기장 속 삼각격자 하이젠베르크 반강자성체의 Y 와 V 는 벌크 대칭이 같은데 녹는 방식이 다르다고 보고됐다 (Seabra 등: Y 는 두 전이, V 는 분류되지 않은 단일 전이; Gvozdikova 등: KT). 공백: 무엇이 둘을 가르는지 모른다. 답: K-A.
- **II. Model and ground manifold.** 바닥 조건 ΣS = Mẑ 는 Y 와 V 를 잇는 축퇴 다양체를 주고, 그 공면 부분은 Lee 등과 Korshunov 가 XY 모형에서 본 링크 원이다. 하이젠베르크 모형에서는 거울상이 π 회전과 같다. (Fig. 1)
- **III. Domain walls and junctions.** 공면 벽은 링크 원을 따라가고, 원이 하나일 때 세 벽을 지나면 거울상에 닿는다: 접착각 π, 접합의 반정수 소용돌이. Euler 수가 판정식이다. (Figs. 2, 3; 증명은 부록 A)
- **IV. Effective theory.** V 상은 ℤ₆ 시계 (χ) 와 XY (φ) 가 ℤ₂ 로 묶인 계이고 Y 상은 묶이지 않은 ℤ₃ 시계 × XY 다. 결함의 스케일 차원에서 r 이 정하는 세 구간이 나온다. dice 격자 (Korshunov 2005) 와의 차이는 이산 자유도가 잠긴다는 점이다. (Fig. 4, Table II)
- **V. Monte Carlo.** 단일 전이에서 지수가 반정수 접합의 관계식을 따르고, 고원형 상이 h* 까지 뻗는다. (Figs. 5, 6, Table I; 세부는 부록 C)
- **VI. Discussion.** (1) Seabra 등의 관찰 (β/ν 일정, 횡 η 의 변화) 이 설명된다. (2) 떠 있는 상은 열린 문제이고 평면 극한 (Lee 등과 Korshunov 의 불일치) 에서부터 남아 있다. (3) 일반 N 과 본 논문의 Euler 수 2 와의 관계. (4) 유효 범위: 가우스 근사, L ≤ 192, 공면 벽.
- **VII. Conclusion.** 서론의 질문에 대한 답 한 문단.
- **Appendices.** A. 정리의 증명. B. 맨 강성과 링크 원의 길이. C. 수치 세부 (벽 안정성, 몬테카를로 매개변수, 자기상관, 외삽). D. 떠 있는 상 자료. E. N = 4.

### 원고에 넣기 전에 필요한 계산
1. 접합 자료에서 Φ₂ 감김을 다시 측정 (지금 값은 부격자별 위상 ψ 로 잰 것). Fig. 2 의 근거.
2. Y 쪽 대조 몬테카를로 (h = 2): η_P 는 Potts 값, η_Q 는 따로 BKT 값을 따르는지. "Y 에서는 묶이지 않는다" 의 수치 근거이고 Fig. 5 의 대비 패널.
3. 다른 방향의 벽과 접합 코어의 공면성 (C2 의 가정을 줄임).
4. 선택: 떠 있는 상 판정 (P(α) 히스토그램).

### 계산 결과 (2026-12-23)
1. Φ₂ 감김: 수렴한 접합에서 V 는 −1 (반지름 8–32), Y 는 0, 정수 소용돌이가 붙잡힌 준안정 Y 는 2. 홀짝이 정리와 같다. (`scripts/junction_phi2_winding.py`)
2. Y 쪽 대조 (h = 2): Potts (T = 0.367) 와 BKT (T = 0.140) 가 분리. BKT 에서 η_Q = 1.05(9), η_P = 0, ρ_s/T = 2/π. η_⊥ = 0.33(3) 은 1/4 와 2.5σ 차이 (유한 크기). (`notes/v-side-phase-diagram.md` 7.5절)
3. 벽의 둘째 방향 (a₁ 로 균일) 도 공면이고 α = 0 (Y), π (V). 접합 코어는 비공면 (반지름 약 8). C2 의 가정은 "코어 밖의 벽이 공면" 으로 좁혀 쓴다.

새로 생긴 주장 C2′: M > 1 에서 반정수 소용돌이는 특이 코어가 없고 (X ≅ S³), 코어는 비공면 상태를 지난다. 위상 [증명], 코어 크기 [수치확인, b = 0.05].

### 다음 단계 (2026-12-23 갱신, v0.3)
- W1–W4 완료: 전 절과 부록 A–E, 그림 6개, 초록. 원고 `manuscript/main.tex`, PDF `manuscript/plateau-junction-draft-v0.3.pdf` (PRB, 11쪽).
- 남은 것: W5 (그림·표 점검 P1–P6, 새 채팅 권장), W6 (기호표·용어 목록), W7 (참고문헌 내용 대응 검사), W8 (데이터 DOI, arXiv 패키지).
- 저자가 정할 것: 공저자, 연구비 문장, 데이터 인용 (Zenodo DOI), 그림 네 항목 (Fig. 1(b) 좌표, 두 단 그림 수, Fig. 3 한 패널, Fig. 4 의 "critical").
- 참고문헌 16편: 10편은 원문 또는 전문 요약으로 내용 확인, 고전 6편 (Kosterlitz–Thouless 1973, Nelson–Kosterlitz 1977, José 등 1977, Villain 등 1980, Henley 1989, Chubukov–Golosov 1991) 은 서지만 Crossref 로 확인. W7 에서 인용 문장과 대조한다.
- 핵심 문장 대조 (초록 / 서론 답 문단 / 결론 첫 문장): 셋 모두 "고원 위에서 ℤ₃ 벽이 스핀 평면의 π 회전" 을 [증명] 세기로, 전이 순서는 "Coulomb-gas 분석이 예측", 몬테카를로는 "오차 안에서 일치" 로 쓴다.
