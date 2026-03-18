# advf 패키지 사용 설명서

> **Version**: 0.0.1.0
> **Purpose**: 공중보건 역학연구를 위한 고급 분석 함수 (매개분석, 경로분석, 다항로지스틱)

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
| 0.0.1.0 | 2025 | 초기 버전 (medf, pathf, multinomf) |

---

## 9. 문의

- **Author**: Jinha Yoon
- **Email**: jinha@dspubs.org
- **GitHub**: https://github.com/jinha-dspub/advf
