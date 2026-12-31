import Mathlib.MeasureTheory.Integral.IntervalIntegral.Basic
import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- Continuous charge barriers with a positive collar. The hypotheses below are
   on *integrated* balances, so no differentiability at a kink is required. -/
open Set Filter MeasureTheory
open scoped Interval
namespace Charge

variable {ι ρ : Type}

/-- The quantity being bounded is w = projected charge - level - memory.
    top bounds its first two terms. miss is a lower bound on w_other - c w.
    debit includes the level velocity with a minus sign. -/
structure Row (ι : Type) where
  top : ℝ
  debit : ℝ
  decay : ℝ
  other : ι
  c : ℝ
  miss : ℝ

def Row.Pass (r : Row ι) (e : ℝ) : Prop :=
  r.top < 0 ∨ (0 ≤ r.decay ∧ r.debit + r.decay * r.top ≤ 0) ∨
  (0 ≤ r.c ∧ e < r.miss)

def Row.Models (r : Row ι) (w : ι → ℝ) (i : ι) (A rate : ℝ) : Prop :=
  0 ≤ A ∧ w i + A ≤ r.top ∧
  (0 ≤ w i → rate ≤ r.debit + r.decay * A) ∧ r.miss ≤ w r.other - r.c * w i

theorem Row.sound {r : Row ι} {w : ι → ℝ} {i : ι} {A rate e : ℝ}
    (ok : r.Pass e) (m : r.Models w i A rate)
    (near : ∀ j, w j ≤ e) (hit : 0 ≤ w i) : rate ≤ 0 := by
  obtain ⟨ha, ht, hf, hl⟩ := m
  rcases ok with k | ⟨hd,h⟩ | ⟨hc,h⟩
  · linarith
  · have z := mul_le_mul_of_nonneg_left (show A ≤ r.top by linarith) hd
    linarith [hf hit]
  · linarith [near r.other, mul_nonneg hc hit]

/-- A phase can use a different progress coordinate, row partition and
   directions from its neighbors. Extend continuous gaps constantly at the ends.
   The balance is only needed on excursions, allowing voltage guard faces. -/
structure Flow (ι ρ : Type) where
  T : ℝ
  duration : 0 ≤ T
  e : ℝ
  pos : 0 < e
  w : ι → ℝ → ℝ
  mem : ι → ℝ → ℝ
  rate : ι → ℝ → ℝ
  cont : ∀ i, Continuous (w i)
  table : ρ → Row ι
  cover : ∀ᵐ t ∂volume, t ∈ Icc 0 T → (∀ j, w j t ≤ e) →
    ∀ i, ∃ k, (table k).Models (fun j => w j t) i (mem i t) (rate i t)
  balance : ∀ i s t, 0 ≤ s → s ≤ t → t ≤ T → (∀ x ∈ Icc s t, 0 ≤ w i x) →
    IntervalIntegrable (rate i) volume s t ∧
    w i t - w i s ≤ ∫ x in s..t, rate i x

structure Phase (ι ρ : Type) extends Flow ι ρ where
  pass : ∀ k, (table k).Pass e

theorem descent (P : Phase ι ρ) (i : ι) {s t : ℝ}
    (hs : 0 ≤ s) (hst : s ≤ t) (ht : t ≤ P.T)
    (alive : ∀ x ∈ Icc s t, ∀ j, P.w j x ≤ P.e)
    (hit : ∀ x ∈ Icc s t, 0 ≤ P.w i x) :
    P.w i t ≤ P.w i s := by
  obtain ⟨hi,hb⟩ := P.balance i s t hs hst ht hit
  have hm : P.rate i ≤ᵐ[volume.restrict (Icc s t)] (fun _ => (0 : ℝ)) := by
    filter_upwards [ae_restrict_of_ae P.cover, ae_restrict_mem measurableSet_Icc] with x hx h
    obtain ⟨k,hk⟩ := hx ⟨hs.trans h.1,h.2.trans ht⟩ (alive x h) i
    exact Row.sound (P.pass k) hk (alive x h) (hit x h)
  have h0 : IntervalIntegrable (fun _ => (0 : ℝ)) volume s t := intervalIntegrable_const
  have hc := intervalIntegral.integral_mono_ae_restrict hst hi h0 hm
  simp only [intervalIntegral.integral_const, smul_zero] at hc
  exact sub_nonpos.mp (hb.trans hc)

/-- The first positive level reached, then the last zero. No open-loop order
   assumption on the coordinates or avoidance of simultaneous contacts. -/
theorem phase [Finite ι] (P : Phase ι ρ) (start : ∀ i, P.w i 0 ≤ 0)
    {t : ℝ} (ht : t ∈ Icc 0 P.T) (i : ι) : P.w i t ≤ 0 := by
  by_contra! bad
  let d := min P.e (P.w i t)
  have dp : 0 < d := lt_min P.pos bad
  let D := ⋃ j, {x | d ≤ P.w j x}
  have cd : IsClosed D := isClosed_iUnion_of_finite fun j =>
    isClosed_le continuous_const (P.cont j)
  have ne : (Icc 0 t ∩ D).Nonempty :=
    ⟨t, ⟨ht.1,le_rfl⟩, mem_iUnion.mpr ⟨i,show d ≤ P.w i t from min_le_right _ _⟩⟩
  obtain ⟨u,hu⟩ := (isCompact_Icc.inter_right cd).exists_isLeast ne
  obtain ⟨⟨h0,h1⟩,h2⟩ := hu.1
  obtain ⟨j,hj⟩ := mem_iUnion.mp h2
  change d ≤ P.w j u at hj
  have upto : ∀ x ∈ Icc 0 u, ∀ k, P.w k x ≤ P.e := by
    intro x hx k
    apply le_trans _ (show d ≤ P.e from min_le_left _ _)
    by_contra! h
    obtain ⟨y,hy,he⟩ := intermediate_value_Icc hx.1 (P.cont k).continuousOn
      (show d ∈ Icc (P.w k 0) (P.w k x) from ⟨(start k).trans dp.le,h.le⟩)
    have hlt : y < x := lt_of_le_of_ne hy.2 (by intro e; subst y; linarith)
    have uy : u ≤ y := hu.2 ⟨⟨hy.1,(hy.2.trans hx.2).trans h1⟩,
      mem_iUnion.mpr ⟨k,he.ge⟩⟩
    exact (not_lt_of_ge (hx.2.trans uy)) hlt
  have nz : (Icc 0 u ∩ {s | P.w j s = 0}).Nonempty := by
    obtain ⟨y,hy,he⟩ := intermediate_value_Icc h0 (P.cont j).continuousOn
      (show (0:ℝ) ∈ Icc (P.w j 0) (P.w j u) from ⟨start j, dp.le.trans hj⟩)
    exact ⟨y,hy,he⟩
  obtain ⟨s,hs⟩ := (isCompact_Icc.inter_right
    (isClosed_eq (P.cont j) continuous_const)).exists_isGreatest nz
  have hz : P.w j s = 0 := hs.1.2
  have hit : ∀ x ∈ Icc s u, 0 ≤ P.w j x := by
    intro x hx
    by_contra! h
    obtain ⟨y,hy,he⟩ := intermediate_value_Icc hx.2 (P.cont j).continuousOn
      (show (0:ℝ) ∈ Icc (P.w j x) (P.w j u) from ⟨h.le, dp.le.trans hj⟩)
    have yx : x < y := lt_of_le_of_ne hy.1 (by intro e; subst y; linarith)
    have ys : y ≤ s := hs.2 ⟨⟨(hs.1.1.1.trans hx.1).trans hy.1,hy.2⟩,he⟩
    exact (not_lt_of_ge (ys.trans hx.1)) yx
  have dec := descent P j hs.1.1.1 hs.1.1.2 (h1.trans ht.2)
    (fun x h => upto x ⟨hs.1.1.1.trans h.1,h.2⟩) hit
  linarith

/-- Nonnegative transfer matrices allow joins, switching impulses and changes
   of basis. The residual includes any change in levels and history. -/
theorem transfer [Fintype ι] {x : ι → ℝ} {y b : ℝ} {a : ι → ℝ}
    (hx : ∀ i, x i ≤ 0) (ha : ∀ i, 0 ≤ a i) (hb : b ≤ 0)
    (jump : y ≤ b + ∑ i, a i * x i) : y ≤ 0 :=
  jump.trans (add_nonpos hb (Finset.sum_nonpos fun i _ =>
    mul_nonpos_of_nonneg_of_nonpos (ha i) (hx i)))

theorem hybrid [Finite ι] (P : ℕ → Phase ι ρ)
    (init : ∀ i, (P 0).w i 0 ≤ 0)
    (reset : ∀ n, (∀ i, (P n).w i (P n).T ≤ 0) → ∀ j, (P (n+1)).w j 0 ≤ 0)
    (n : ℕ) {t : ℝ} (ht : t ∈ Icc 0 (P n).T) (i : ι) :
    (P n).w i t ≤ 0 := by
  have beginOK : ∀ k, ∀ j, (P k).w j 0 ≤ 0 := by
    intro k
    induction k with
    | zero => exact init
    | succ k ih =>
      exact reset k fun j => phase (P k) ih ⟨(P k).duration,le_rfl⟩ j
  exact phase (P n) (beginOK n) ht i

#print axioms hybrid
end Charge
