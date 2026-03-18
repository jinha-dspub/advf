# advf 패키지 사용 설명서

> **Version**: 0.0.2.0
> **Purpose**: 공중보건 역학연구를 위한 고급 분석 함수 (매개분석, 경로분석, 다항로지스틱, Modified Poisson, E-value, 부가적 상호작용)

---

## 1. 설치 및 로드

```r
# GitHub에서 설치
devtools::install_github("jinha-dspub/advf")

# 필수 의존성 패키지 설치 (경로분석 사용시)
install.packages("lavaan")
install.packages("nnet")

# 패키지 로드
library(advf)
```

---

## 2. 함수 개요

### 2.1 매개분석 (Mediation Analysis)

| 함수 | 설명 | 반환값 |
|------|------|--------|
| `medf(data, X, M, Y, covars, family)` | Baron & Kenny 매개분석 + Sobel test | list |
| `medTabf(result)` | 매개분석 결과 HTML 테이블 | htmlTable |

### 2.2 경로분석 (Path Analysis - SEM)

| 함수 | 설명 | 반환값 |
|------|------|--------|
| `pathf(data, model)` | lavaan 기반 경로분석 | lavaan object |
| `pathTabf(fit)` | 경로분석 결과 HTML 테이블 | htmlTable |

### 2.3 다항 로지스틱 회귀 (Multinomial Logistic)

| 함수 | 설명 | 반환값 |
|------|------|--------|
| `multinomf(data, formula, ref)` | 다항 로지스틱 회귀 | multinom object |
| `multinomTabf(model)` | RRR (95% CI) 테이블 | htmlTable |
| `multinomPlotf(model)` | RRR Forest plot | ggplot |

### 2.4 Modified Poisson (유병률비)

| 함수 | 설명 | 반환값 |
|------|------|--------|
| `prf(data, formula)` | Modified Poisson (robust SE) | list |
| `prTabf(result)` | PR (95% CI) 테이블 | htmlTable |

### 2.5 E-value (민감도 분석)

| 함수 | 설명 | 반환값 |
|------|------|--------|
| `evalf(RR, ci_lower, ci_upper)` | 측정되지 않은 교란 민감도 | list (콘솔 출력) |

### 2.6 부가적 상호작용 (Additive Interaction)

| 함수 | 설명 | 반환값 |
|------|------|--------|
| `interAdditivef(data, Y, X1, X2, covars)` | RERI, AP, S 계산 | list |
| `interAdditiveTabf(result)` | 결과 HTML 테이블 | htmlTable |

---

## 3. 상세 사용법

### 3.1 매개분석 (Mediation Analysis)

단면연구에서 매개효과(Indirect Effect)를 검정합니다.

```
X (독립변수) ──────────────────────> Y (종속변수)
       │         직접효과 (c')           ↑
       │                                 │
       └────> M (매개변수) ──────────────┘
         a path            b path

간접효과 = a × b
총효과(c) = 직접효과(c') + 간접효과(a×b)
```

#### 예시: 교대근무 → 수면장애 → 우울증

```r
# 매개분석 실행
result <- medf(
  data = df,
  X = "shift_work",        # 독립변수 (교대근무)
  M = "sleep_disorder",    # 매개변수 (수면장애)
  Y = "depression",        # 종속변수 (우울증)
  covars = c("age", "sex"),# 보정변수
  family = "binomial"      # 이분형 종속변수
)

# 결과 확인
result$total_effect       # 총효과 (c)
result$direct_effect      # 직접효과 (c')
result$indirect_effect    # 간접효과 (a×b)
result$proportion_mediated # 매개비율 (%)
result$sobel_test         # Sobel test 결과

# 결과 테이블 출력
medTabf(result)
```

#### 출력 예시:
```
| Effect                              | Estimate | SE    | p.value |
|-------------------------------------|----------|-------|---------|
| Total Effect (shift_work -> dep)    | 0.452    | 0.089 | <0.001  |
| Path a (shift_work -> sleep)        | 0.325    | 0.076 | <0.001  |
| Path b (sleep -> dep)               | 0.518    | 0.082 | <0.001  |
| Direct Effect (shift_work -> dep)   | 0.284    | 0.091 | 0.002   |
| Indirect Effect (via sleep)         | 0.168    | 0.052 | 0.001   |

Proportion Mediated: 37.2%
```

---

### 3.2 경로분석 (Path Analysis with SEM)

다중 매개변수나 복잡한 경로 모형에 사용합니다. **lavaan 패키지 필요**

```r
# 경로 모형 정의 (lavaan 문법)
model <- '
  # 직접 경로
  depression ~ c*shift_work + b*sleep_disorder

  # 매개 경로
  sleep_disorder ~ a*shift_work

  # 간접효과 및 총효과 정의
  indirect := a*b
  total := c + a*b
'

# 경로분석 실행
fit <- pathf(df, model)

# 결과 확인
summary(fit)

# 결과 테이블
pathTabf(fit)
```

#### 다중 매개변수 예시

```r
model <- '
  # 종속변수
  depression ~ c*shift_work + b1*sleep + b2*stress

  # 매개변수들
  sleep ~ a1*shift_work
  stress ~ a2*shift_work

  # 간접효과
  indirect1 := a1*b1
  indirect2 := a2*b2
  total_indirect := indirect1 + indirect2
'

fit <- pathf(df, model)
pathTabf(fit)
```

---

### 3.3 다항 로지스틱 회귀 (Multinomial Logistic)

3개 이상의 범주를 가진 종속변수 분석에 사용합니다. **nnet 패키지 필요**

#### 예시: 직무스트레스 유형 (4분류) 예측

```r
# 직무스트레스 유형: Low strain, Passive, Active, High strain
mod <- multinomf(
  data = df,
  formula = jdc_group ~ age + sex + work_hours + education,
  ref = "low_strain"  # 기준 범주
)

# 결과 테이블 (RRR: Relative Risk Ratio)
multinomTabf(mod)

# Forest plot
multinomPlotf(mod, title = "Predictors of Job Strain Category")
```

#### 출력 예시:
```
| Variable   | Passive RRR     | Active RRR      | High Strain RRR |
|------------|-----------------|-----------------|-----------------|
| age        | 1.02 (0.99-1.05)| 1.01 (0.98-1.04)| 1.03 (1.00-1.06)|
| sex_female | 1.25 (1.05-1.49)| 0.89 (0.74-1.07)| 1.45 (1.18-1.78)|
| work_hours | 1.08 (1.02-1.14)| 1.15 (1.08-1.22)| 1.32 (1.22-1.43)|
```

---

### 3.4 Modified Poisson Regression (유병률비)

**유병률 > 10%일 때** 로지스틱 회귀의 OR은 PR을 과대추정합니다.
Modified Poisson은 Robust (sandwich) SE를 사용하여 **PR을 직접 추정**합니다.

```r
# 필수 패키지
install.packages(c("sandwich", "lmtest"))

# Modified Poisson 실행
result <- prf(df, msd ~ shift_work + age + sex)

# 결과 테이블
prTabf(result)
```

#### 출력 예시:
```
| Variables   | PR (95% CI)       | p-value |
|-------------|-------------------|---------|
| shift_work  | 1.35 (1.18-1.54)  | <0.001  |
| age         | 1.02 (1.01-1.03)  | <0.001  |
| sex_female  | 1.23 (1.08-1.40)  | 0.002   |
```

#### 언제 사용?
- **유병률 > 10%**: OR 대신 PR 보고 권장
- **횡단면 연구**: RR 해석이 적합한 경우
- **유병률 연구**: 직접적인 유병률비 추정

---

### 3.5 E-value (민감도 분석)

**측정되지 않은 교란요인**에 대한 민감도를 평가합니다.
E-value는 관찰된 연관성을 완전히 설명하기 위해 필요한 **최소 교란 강도**입니다.

```r
# PR = 1.35 (95% CI: 1.18-1.54)인 경우
evalf(RR = 1.35, ci_lower = 1.18, ci_upper = 1.54)
```

#### 출력 예시:
```
=== E-value Analysis ===
Point Estimate (RR/PR): 1.35
95% CI: 1.18 - 1.54

E-value (point estimate): 2.02
E-value (CI limit): 1.64

Interpretation:
  An unmeasured confounder would need to be associated with
  both exposure and outcome by RR >= 2.02 to explain away
  the observed effect.
```

#### 해석 가이드
- **E-value > 2**: 측정되지 않은 교란이 강력해야 함 (비교적 견고)
- **E-value ~ 1.5**: 약한 교란도 영향 가능 (주의 필요)
- **E-value CI > 1**: 신뢰구간도 교란에 강건함

---

### 3.6 부가적 상호작용 (Additive Interaction)

**공중보건학적 상호작용**을 평가합니다. 곱셈적 상호작용(OR × OR)과 달리,
부가적 상호작용(RERI, AP, S)은 **실제 초과 위험**을 반영합니다.

```r
# 교대근무(X1) × 수면장애(X2) -> 우울증(Y)
result <- interAdditivef(
  data = df,
  Y = "depression",
  X1 = "shift_work",
  X2 = "sleep_problem",
  covars = c("age", "sex")
)

# 결과 테이블
interAdditiveTabf(result)
```

#### 출력 예시:
```
=== Additive Interaction Analysis ===

Odds Ratios (reference: neither exposure):
  OR (X1 only): 1.25
  OR (X2 only): 1.80
  OR (both):    2.50

Additive Interaction Measures:
  RERI: 0.45 (95% CI: 0.12 to 0.78), p = 0.008
  AP:   0.18 (95% CI: 0.05 to 0.31)
  S:    1.43
```

#### 해석 기준

| 지표 | 시너지 | 무효과 | 길항 |
|------|--------|--------|------|
| RERI | > 0 | = 0 | < 0 |
| AP | > 0 | = 0 | < 0 |
| S | > 1 | = 1 | < 1 |

- **RERI (Relative Excess Risk)**: 상호작용으로 인한 초과 위험
- **AP (Attributable Proportion)**: 이중 노출자 중 상호작용에 귀속되는 비율
- **S (Synergy Index)**: 시너지 정도 (> 1: 시너지, < 1: 길항)

---

## 4. 분석 가이드

### 4.1 매개분석 vs 경로분석 선택

| 상황 | 권장 함수 |
|------|----------|
| 단일 매개변수 | `medf()` |
| 다중 매개변수 | `pathf()` |
| 직렬 매개 (X → M1 → M2 → Y) | `pathf()` |
| 조절된 매개 | `pathf()` with interaction |

### 4.2 매개분석 해석 기준

| 결과 패턴 | 해석 |
|-----------|------|
| 간접효과 유의, 직접효과 유의 | 부분 매개 (Partial Mediation) |
| 간접효과 유의, 직접효과 비유의 | 완전 매개 (Full Mediation) |
| 간접효과 비유의 | 매개효과 없음 (No Mediation) |

### 4.3 다항 로지스틱 해석

- **RRR > 1**: 해당 범주에 속할 상대 위험 증가
- **RRR < 1**: 해당 범주에 속할 상대 위험 감소
- **RRR = 1**: 연관 없음

---

## 5. Phase 연동

### Phase 5+ (고급분석)

```r
# 1. 매개분석
result <- medf(df, X = "exposure", M = "mediator", Y = "outcome",
               covars = c("age", "sex"), family = "binomial")
medTabf(result)

# 2. 경로분석 (복잡한 모형)
fit <- pathf(df, model)
pathTabf(fit)

# 3. 다항 로지스틱 (다범주 결과변수)
mod <- multinomf(df, outcome_4cat ~ predictors, ref = "reference")
multinomTabf(mod)
```

---

## 6. 의존성 패키지

| 패키지 | 용도 | 설치 |
|--------|------|------|
| lavaan | 경로분석 (SEM) | `install.packages("lavaan")` |
| nnet | 다항 로지스틱 | `install.packages("nnet")` |
| sandwich | Modified Poisson (robust SE) | `install.packages("sandwich")` |
| lmtest | Modified Poisson (coeftest) | `install.packages("lmtest")` |
| mediation | 부트스트랩 매개분석 (선택) | `install.packages("mediation")` |

---

## 7. 주의사항

### 7.1 단면연구의 한계
- 매개분석/경로분석은 **인과관계를 증명하지 않음**
- 시간적 선후관계 가정이 필요
- 결과 해석시 "연관성" 또는 "경로"로 표현

### 7.2 표본 크기
- SEM/경로분석: 최소 200명 이상 권장
- 다항 로지스틱: 각 범주당 최소 10-20명의 사건 수

### 7.3 다중공선성
- 매개변수와 독립변수 간 높은 상관관계 주의
- VIF 확인 권장

---

## 8. 버전 이력

| Version | Date | Changes |
|---------|------|---------|
| 0.0.2.0 | 2025 | PRf, evalf, interAdditivef 추가 |
| 0.0.1.0 | 2025 | 초기 버전 (medf, pathf, multinomf) |

---

## 9. 문의

- **Author**: Jinha Yoon
- **Email**: jinha@dspubs.org
- **GitHub**: https://github.com/jinha-dspub/advf
