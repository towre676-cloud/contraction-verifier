import Lean

namespace InstrumentProofs

theorem target_recovery_iff {X Y Z : Type} (A : X → Y) (T : X → Z) :
    (∀ x y, A x = A y → T x = T y) ↔
    (∀ x y, T x ≠ T y → A x ≠ A y) := by
  classical
  constructor
  · intro h x y ht ha
    exact ht (h x y ha)
  · intro h x y ha
    apply Classical.byContradiction
    intro ht
    exact h x y ht ha

theorem reconstruction_factor {X Y Z : Type} (A : X → Y) (T : X → Z)
    (L : Y → Z) (h : ∀ x, T x = L (A x)) :
    ∀ x y, A x = A y → T x = T y := by
  intro x y hxy
  rw [h x, h y, hxy]

theorem fault_support {I V X : Type} (obs : X → I → V)
    (received : I → V) (x z : X) (E B C : I → Prop)
    (hx : ∀ i, ¬ E i → ¬ B i → obs x i = received i)
    (hz : ∀ i, ¬ E i → ¬ C i → obs z i = received i) :
    ∀ i, obs x i ≠ obs z i → E i ∨ B i ∨ C i := by
  classical
  intro i h
  by_cases he : E i
  · exact Or.inl he
  by_cases hb : B i
  · exact Or.inr (Or.inl hb)
  by_cases hc : C i
  · exact Or.inr (Or.inr hc)
  exact False.elim (h ((hx i he hb).trans (hz i he hc).symm))

theorem correction {I V X Z : Type} (obs : X → I → V)
    (target : X → Z) (received : I → V) (x z : X)
    (E B C : I → Prop)
    (hx : ∀ i, ¬ E i → ¬ B i → obs x i = received i)
    (hz : ∀ i, ¬ E i → ¬ C i → obs z i = received i)
    (hsep : (∀ i, obs x i ≠ obs z i → E i ∨ B i ∨ C i) →
      target x = target z) : target x = target z := by
  exact hsep (fault_support obs received x z E B C hx hz)

theorem bounded_lift (x y m H : Nat) (hx : x ≤ H) (hy : y ≤ H)
    (hH : H < m) (h : x % m = y % m) : x = y := by
  have hxm : x < m := Nat.lt_of_le_of_lt hx hH
  have hym : y < m := Nat.lt_of_le_of_lt hy hH
  simpa only [Nat.mod_eq_of_lt hxm, Nat.mod_eq_of_lt hym] using h

def indicator {A : Type} [DecidableEq A] (zero x : A) : Nat :=
  if x = zero then 0 else 1

theorem six_channel_distance {A : Type} [DecidableEq A]
    (zero : A) (add : A → A → A)
    (left : ∀ a, add zero a = a) (right : ∀ a, add a zero = a)
    (a b c : A) (h : a ≠ zero ∨ b ≠ zero ∨ c ≠ zero) :
    3 ≤ indicator zero a + indicator zero b + indicator zero c +
      indicator zero (add a b) + indicator zero (add a c) +
      indicator zero (add b c) := by
  by_cases ha : a = zero <;> by_cases hb : b = zero <;> by_cases hc : c = zero
  all_goals simp [indicator, ha, hb, hc, left, right] at h ⊢
  all_goals omega

theorem complementary_observations (x y x' y' : Int)
    (h₁ : x + y = x' + y') (h₂ : y = y') : x = x' := by omega

theorem first_probe_collision :
    (0 : Int) + 1 = 1 + 0 ∧ (0 : Int) ≠ 1 := by decide

theorem second_probe_collision :
    (0 : Int) = 0 ∧ (0 : Int) ≠ 1 := by decide

end InstrumentProofs
