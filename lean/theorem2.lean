module

public import Mathlib
public section

open Filter MeasureTheory ProbabilityTheory
open scoped BigOperators Topology

noncomputable section

namespace ARTest

def clipRatio (a c : ℝ) : ℝ :=
  min 1 (c / a)

lemma clipRatio_nonneg {a c : ℝ}
    (ha : 0 < a) (hc : 0 ≤ c) :
    0 ≤ clipRatio a c := by
  unfold clipRatio
  exact le_min zero_le_one (div_nonneg hc ha.le)

lemma clipRatio_le_one (a c : ℝ) :
    clipRatio a c ≤ 1 := by
  unfold clipRatio
  exact min_le_left _ _

lemma ratio_bound_ordered {a b c : ℝ}
    (ha : 0 < a)
    (hb : 0 < b)
    (hc : 0 ≤ c)
    (hab : a ≤ b) :
    |clipRatio a c - clipRatio b c|
      ≤ (b - a) / b := by
  have hdiv : c / b ≤ c / a :=
    div_le_div_of_nonneg_left hc ha hab
  have hmono : clipRatio b c ≤ clipRatio a c := by
    unfold clipRatio
    exact min_le_min le_rfl hdiv
  rw [abs_of_nonneg (sub_nonneg.mpr hmono)]
  by_cases hbc : b ≤ c
  · have h1 : 1 ≤ c / a :=
      (le_div_iff₀ ha).2 (by linarith)
    have h2 : 1 ≤ c / b :=
      (le_div_iff₀ hb).2 (by linarith)
    simp only [clipRatio, min_eq_left h1,
      min_eq_left h2, sub_self]
    exact div_nonneg (sub_nonneg.mpr hab) hb.le
  · have hcb : c ≤ b := by linarith
    have h2 : c / b ≤ 1 :=
      (div_le_iff₀ hb).2 (by simpa using hcb)
    by_cases hac : a ≤ c
    · have h1 : 1 ≤ c / a :=
        (le_div_iff₀ ha).2 (by simpa using hac)
      simp only [clipRatio, min_eq_left h1,
        min_eq_right h2]
      apply (le_div_iff₀ hb).2
      have hmul : c / b * b = c := by
        field_simp [ne_of_gt hb]
      nlinarith
    · have hca : c ≤ a := by linarith
      have h1 : c / a ≤ 1 :=
        (div_le_iff₀ ha).2 (by simpa using hca)
      simp only [clipRatio, min_eq_right h1,
        min_eq_right h2]
      calc
        c / a - c / b =
            ((b - a) / b) * (c / a) := by
              field_simp [ne_of_gt ha, ne_of_gt hb]
        _ ≤ (b - a) / b :=
          mul_le_of_le_one_right
            (div_nonneg (sub_nonneg.mpr hab) hb.le)
            h1

theorem ratio_bound {a b c : ℝ}
    (ha : 0 < a)
    (hb : 0 < b)
    (hc : 0 ≤ c) :
    |clipRatio a c - clipRatio b c|
      ≤ |a - b| / max a b := by
  by_cases hab : a ≤ b
  · rw [max_eq_right hab,
        abs_of_nonpos (sub_nonpos.mpr hab),
        neg_sub]
    exact ratio_bound_ordered ha hb hc hab
  · have hba : b ≤ a := by linarith
    rw [max_eq_left hba,
        abs_of_nonneg (sub_nonneg.mpr hba),
        abs_sub_comm (clipRatio a c) (clipRatio b c)]
    exact ratio_bound_ordered hb ha hc hba
def empiricalMean (n : ℕ) (v : ℕ → ℝ) : ℝ :=
  (∑ i ∈ Finset.range n, v i) / (n : ℝ)
def lowDensity (b δ : ℝ) : ℝ :=
  if b < δ then 1 else 0

lemma pointwise_bound {a b c Δ δ : ℝ}
    (ha : 0 < a)
    (hb : 0 < b)
    (hc : 0 ≤ c)
    (hΔ : 0 ≤ Δ)
    (hδ : 0 < δ)
    (herr : |a - b| ≤ Δ) :
    |clipRatio a c - clipRatio b c|
      ≤ Δ / δ + lowDensity b δ := by
  by_cases h : b < δ
  · have h1 := clipRatio_nonneg ha hc
    have h2 := clipRatio_nonneg hb hc
    have h3 := clipRatio_le_one a c
    have h4 := clipRatio_le_one b c
    have hbounded :
        |clipRatio a c - clipRatio b c| ≤ 1 := by
      apply abs_le.mpr
      constructor <;> linarith
    have hnonneg : 0 ≤ Δ / δ :=
      div_nonneg hΔ hδ.le
    simp only [lowDensity, ite_eq_left h]
    linarith
  · have hdb : δ ≤ b := le_of_not_gt h
    have hdmax : δ ≤ max a b :=
      hdb.trans (le_max_right a b)
    have hm : 0 < max a b :=
      hb.trans_le (le_max_right a b)
    simp only [lowDensity, ite_eq_right h, add_zero]
    calc
      |clipRatio a c - clipRatio b c|
          ≤ |a - b| / max a b :=
            ratio_bound ha hb hc
      _ ≤ Δ / max a b :=
            div_le_div_of_nonneg_right herr hm.le
      _ ≤ Δ / δ :=
            div_le_div_of_nonneg_left hΔ hδ hdmax

theorem empirical_bound
    (n : ℕ)
    (hn : 0 < n)
    (a b c : ℕ → ℝ)
    (Δ δ : ℝ)
    (ha : ∀ i, 0 < a i)
    (hb : ∀ i, 0 < b i)
    (hc : ∀ i, 0 ≤ c i)
    (hΔ : 0 ≤ Δ)
    (hδ : 0 < δ)
    (herr : ∀ i, |a i - b i| ≤ Δ) :
    |empiricalMean n (fun i => clipRatio (a i) (c i))
      - empiricalMean n (fun i => clipRatio (b i) (c i))|
      ≤ Δ / δ
        + empiricalMean n (fun i => lowDensity (b i) δ) := by
  have hnR : 0 < (n : ℝ) := by
    exact_mod_cast hn
  have hsum :
      (∑ i ∈ Finset.range n,
        |clipRatio (a i) (c i)
          - clipRatio (b i) (c i)|)
      ≤
      ∑ i ∈ Finset.range n,
        (Δ / δ + lowDensity (b i) δ) := by
    apply Finset.sum_le_sum
    intro i hi
    exact pointwise_bound
      (ha i) (hb i) (hc i) hΔ hδ (herr i)
  unfold empiricalMean
  rw [← sub_div, ← Finset.sum_sub_distrib,
      abs_div, abs_of_nonneg hnR.le]
  calc
    _ ≤
        (∑ i ∈ Finset.range n,
          |clipRatio (a i) (c i)
            - clipRatio (b i) (c i)|) / (n : ℝ) := by
          apply div_le_div_of_nonneg_right _ hnR.le
          exact Finset.abs_sum_le_sum_abs _ _
    _ ≤
        (∑ i ∈ Finset.range n,
          (Δ / δ + lowDensity (b i) δ)) / (n : ℝ) :=
          div_le_div_of_nonneg_right hsum hnR.le
    _ = _ := by
          rw [Finset.sum_add_distrib]
          simp only [Finset.sum_const,
            Finset.card_range, nsmul_eq_mul]
          field_simp [ne_of_gt hnR]

theorem ar_convergence
    {Ω : Type*}
    [MeasurableSpace Ω]
    (P : Measure Ω)
    [IsProbabilityMeasure P]
    (rho oracle Δ : ℕ → Ω → ℝ)
    (B : ℝ → ℕ → Ω → ℝ)
    (L : ℝ → ℝ)
    (θ : ℝ)
    -- Uniform consistency of the density estimator.
    (hΔ : TendstoInMeasure P Δ atTop (fun _ => 0))
    -- WLLN applied to the oracle statistic.
    (horacle : TendstoInMeasure P oracle atTop
      (fun _ => θ))
    -- WLLN applied to the low-density indicators.
    (hB : ∀ δ > 0,
      TendstoInMeasure P (B δ) atTop
        (fun _ => L δ))
    -- P(f(X) < δ) tends to zero as δ tends to zero.
    (hL : ∀ ε > 0, ∃ δ > 0, L δ < ε)
    -- Deterministic bound established above.
    (hbound : ∀ n ω δ, 0 < δ →
      |rho n ω - oracle n ω|
        ≤ Δ n ω / δ + B δ n ω) :
    TendstoInMeasure P rho atTop (fun _ => θ) := by
  apply tendstoInMeasure_iff_measureReal_norm.mpr
  intro ε hε
  obtain ⟨δ, hδ, hLδ⟩ :=
    hL (ε / 4) (by positivity)
  have h1 :=
    tendstoInMeasure_iff_measureReal_norm.mp hΔ
      (ε * δ / 4) (by positivity)
  have h2 :=
    tendstoInMeasure_iff_measureReal_norm.mp
      (hB δ hδ) (ε / 4) (by positivity)
  have h3 :=
    tendstoInMeasure_iff_measureReal_norm.mp
      horacle (ε / 4) (by positivity)
  apply Metric.tendsto_nhds.mpr
  intro η hη
  have hη3 : 0 < η / 3 := by positivity
  have e1 := h1.eventually (gt_mem_nhds hη3)
  have e2 := h2.eventually (gt_mem_nhds hη3)
  have e3 := h3.eventually (gt_mem_nhds hη3)
  filter_upwards [e1, e2, e3] with n hn1 hn2 hn3
  let A : Set Ω :=
    {ω | ε * δ / 4 ≤ ‖Δ n ω - 0‖}
  let C : Set Ω :=
    {ω | ε / 4 ≤ ‖B δ n ω - L δ‖}
  let D : Set Ω :=
    {ω | ε / 4 ≤ ‖oracle n ω - θ‖}
  have hsubset :
      {ω | ε ≤ ‖rho n ω - θ‖}
        ⊆ (A ∪ C) ∪ D := by
    intro ω hω
    by_contra hout
    have ha : ω ∉ A :=
      fun h => hout (Or.inl (Or.inl h))
    have hc : ω ∉ C :=
      fun h => hout (Or.inl (Or.inr h))
    have hd : ω ∉ D :=
      fun h => hout (Or.inr h)
    have ha0 : ¬ ε * δ / 4 ≤ ‖Δ n ω‖ := by
      simpa [A, sub_zero] using ha
    have ha' : |Δ n ω| < ε * δ / 4 := by
      simpa [Real.norm_eq_abs] using
        (lt_of_not_ge ha0)
    have hc0 : ¬ ε / 4 ≤ ‖B δ n ω - L δ‖ := by
      simpa [C] using hc
    have hc' : |B δ n ω - L δ| < ε / 4 := by
      simpa [Real.norm_eq_abs] using
        (lt_of_not_ge hc0)
    have hd0 : ¬ ε / 4 ≤ ‖oracle n ω - θ‖ := by
      simpa [D] using hd
    have hd' : |oracle n ω - θ| < ε / 4 := by
      simpa [Real.norm_eq_abs] using
        (lt_of_not_ge hd0)
    have hΔsmall : Δ n ω / δ < ε / 4 := by
      apply (div_lt_iff₀ hδ).2
      linarith [le_abs_self (Δ n ω)]
    have hBsmall : B δ n ω < ε / 2 := by
      linarith [le_abs_self (B δ n ω - L δ)]
    have htri :
        |rho n ω - θ|
          ≤ |rho n ω - oracle n ω|
            + |oracle n ω - θ| :=
      abs_sub_le _ _ _
    have hsmall : |rho n ω - θ| < ε := by
      linarith [hbound n ω δ hδ]
    have hlarge : ε ≤ |rho n ω - θ| := by
      simpa [Real.norm_eq_abs] using hω
    linarith
  have hmeasure :
      P.real {ω | ε ≤ ‖rho n ω - θ‖}
        ≤ P.real A + P.real C + P.real D := by
    calc
      _ ≤ P.real ((A ∪ C) ∪ D) :=
        measureReal_mono hsubset
      _ ≤ P.real (A ∪ C) + P.real D :=
        measureReal_union_le _ _
      _ ≤ P.real A + P.real C + P.real D :=
        add_le_add (measureReal_union_le A C) le_rfl
  have hn1' : P.real A < η / 3 := hn1
  have hn2' : P.real C < η / 3 := hn2
  have hn3' : P.real D < η / 3 := hn3
  rw [Real.dist_eq, sub_zero,
      abs_of_nonneg measureReal_nonneg]
  linarith

theorem min_identity (a b : ℝ) :
    min a b = (a + b - |a - b|) / 2 := by
  by_cases h : a ≤ b
  · rw [min_eq_left h, abs_of_nonpos (sub_nonpos.mpr h)]
    ring
  · have h' : b ≤ a := le_of_not_ge h
    rw [min_eq_right h', abs_of_nonneg (sub_nonneg.mpr h')]
    ring
theorem overlap_eq_one_sub_TV
    {S : Type*}
    [MeasurableSpace S]
    (μ : Measure S)
    (f f₀ : S → ℝ)
    (hf : Integrable f μ)
    (hf₀ : Integrable f₀ μ)
    (h1 : (∫ x, f x ∂μ) = 1)
    (h2 : (∫ x, f₀ x ∂μ) = 1) :
    (∫ x, min (f x) (f₀ x) ∂μ)
      = 1 - (1 / 2 : ℝ) *
        (∫ x, |f x - f₀ x| ∂μ) := by
  have habs :
      Integrable (fun x => |f x - f₀ x|) μ :=
    (hf.sub hf₀).abs
  calc
    ∫ (x : S), min (f x) (f₀ x) ∂μ
    = ∫ (x : S), (f x + f₀ x - |f x - f₀ x|) / 2 ∂μ := by
      apply integral_congr_ae
      filter_upwards with x
      exact min_identity (f x) (f₀ x)
    _ = (∫ (x : S), f x + f₀ x - |f x - f₀ x| ∂μ) / 2 := by
      simp_rw [div_eq_mul_inv]
      rw [integral_mul_const]
    _ = ((∫ x, f x ∂μ) + (∫ x, f₀ x ∂μ)
      - ∫ x, |f x - f₀ x| ∂μ) / 2 := by
      change (∫ x, ((f + f₀) x - (fun x => |f x - f₀ x|) x) ∂μ) / 2 = _
      rw [integral_sub (hf.add hf₀) habs]
      change
        ((∫ x, f x + f₀ x ∂μ) - ∫ x, |f x - f₀ x| ∂μ) / 2 = _
      rw [integral_add hf hf₀]
    _ = 1 - (1 / 2 : ℝ) * (∫ x, |f x - f₀ x| ∂μ) := by
      rw [h1, h2]
      ring

end ARTest
