import MobsPy.StochasticRateUnits

/-! Availability of reactants in custom irreversible stochastic channels. -/
namespace MobsPy.ReactantAvailability

open ArithmeticRates MassAction ParticleUnits StochasticMassAction StochasticRateUnits

private theorem prod_zero {xs : List Rat} (h : 0 ∈ xs) : xs.prod = 0 := by
  induction xs with
  | nil => simp at h
  | cons x xs ih =>
    rcases List.mem_cons.mp h with hx | ht
    · simp [← hx]
    · simp [ih ht]

/-- A shortage of a repeated reactant disables even a constant custom law.
At zero particles the factor for the second copy vanishes. At a positive
count N below the multiplicity the factor with index N vanishes. -/
theorem repeated_shortage (rs : List Reactant) (r : Reactant) (member : r ∈ rs)
    (repeated : 2 ≤ r.multiplicity) (n : Counts) (short : n r.species < r.multiplicity)
    (p : Positive) (flux : Rat) : eventRate rs n p flux = 0 := by
  have blocked : correction rs n = 0 := by
    apply prod_zero
    apply List.mem_flatMap.mpr
    refine ⟨r, member, List.mem_map.mpr ?_⟩
    let i := max 1 (n r.species)
    have inside : i < r.multiplicity := by dsimp [i]; omega
    have nonzero : i ≠ 0 := by dsimp [i]; omega
    have exhausted : ¬ i < n r.species := by dsimp [i]; omega
    exact ⟨i, List.mem_range.mpr inside, by simp [nonzero, exhausted]⟩
  simp [eventRate, blocked]

/-- Each substrate has its own Michaelis constant and amount/concentration mode. -/
structure Substrate where
  name : String
  km : String
  mode : Mode

/-- Starting with the maximum rate, each substrate contributes x/(K+x).
The grouping follows Python's left-associative multiplication and division. -/
def saturating (vmax : String) : List Substrate → Rate
  | [] => .atom (.parameter vmax)
  | s :: rest =>
    let x := Tree.atom (Atom.species s.name s.mode)
    .binary .div (.binary .mul (saturating vmax rest) x)
      (.binary .add (.atom (.parameter s.km)) x)

/-- Every factor has a positive denominator at every particle state. An empty
substrate gives an actual zero value, including when other factors are present. -/
theorem saturating_defined (vmax : String) (ss : List Substrate) (resolve : Mode → Mode)
    (p v : Positive) (n : Counts) (k : String → Rat)
    (positive : ∀ s ∈ ss, 0 < k s.km) :
    ∃ h, (resolveModes resolve (saturating vmax ss)).eval (state p v n k).read = some h ∧
      (∀ s ∈ ss, n s.name = 0 → h = 0) := by
  induction ss with
  | nil => exact ⟨_, rfl, by simp⟩
  | cons s rest ih =>
    obtain ⟨h, evalRest, emptyRest⟩ := ih (fun t ht => positive t (by simp [ht]))
    let amount := amounts p n s.name
    let x := match resolve s.mode with | .count => amount | _ => amount / v.val
    have readX : (state p v n k).read (.species s.name (resolve s.mode)) = some x := by
      cases hm : resolve s.mode <;> simp [State.read, state, x, hm, amount]
    have ha : 0 ≤ amount := by
      exact Rat.mul_nonneg Rat.natCast_nonneg (Rat.le_of_lt (Rat.inv_pos.mpr p.property))
    have hx : 0 ≤ x := by
      cases hm : resolve s.mode <;> simp only [x, hm] <;> first
        | exact ha
        | exact Rat.mul_nonneg ha (Rat.le_of_lt (Rat.inv_pos.mpr v.property))
    have hk := positive s List.mem_cons_self
    have den : k s.km + x ≠ 0 := by grind
    have readK : (state p v n k).read (.parameter s.km) = some (k s.km) := rfl
    refine ⟨h*x/(k s.km+x), ?_, ?_⟩
    · simp [saturating, resolveModes, Tree.eval, evalRest, readX, Op.apply,
        readK, den]
    · intro t ht missing
      rcases List.mem_cons.mp ht with eq | tail
      · subst t
        have zero : amount = 0 := by simp [amount, amounts, nativeAmount, missing, Rat.div_def]
        cases hm : resolve s.mode <;> simp [x, hm, zero, Rat.div_def]
      · simp [emptyRest t tail missing, Rat.div_def]

end MobsPy.ReactantAvailability
