import MobsPy.FamilyModel
import MobsPySource.ExitRates

/-! Initial particle state and finite jump-path likelihood factors. For a path
with holding times tᵢ, each jump contributes qᵢⱼ exp(-λᵢ tᵢ); the final
observation contributes exp(-λₖ tₖ). Only the rational rates enter this proof. -/
namespace MobsPySource.ParticlePaths
open MobsPy MobsPy.FamilyModel MobsPy.StochasticMassAction TransitionRates

def state (particles : List (String × Rat)) : Counts := fun name =>
  (particles.map fun (s,n) => if s = name then n.floor.toNat else 0).sum

private theorem sum_nat_perm {xs ys : List Nat} (h : xs.Perm ys) : xs.sum = ys.sum := by
  induction h with
  | nil => rfl
  | cons _ _ ih => simp [ih]
  | swap => simp [Nat.add_left_comm]
  | trans _ _ left right => exact left.trans right

theorem same_state {want native p} (ok : checkInitial want native p = true) :
    state (native.map fun (s,a) => (s,p.val * a)) = state want := by
  funext name
  exact sum_nat_perm ((checked_initial ok).2.2.map _)

structure Factors where
  jumps : List (Rat × Rat) -- exit rate and rate to the specified next state
  finalExit : Rat

private noncomputable def factorsWith (total : Counts → (Counts → Prop) → Option Rat)
    (start : Counts) (path : List Counts) : Option Factors := by
  classical
  exact do
    let exitRate ← total start (· ≠ start)
    match path with
    | [] => return ⟨[],exitRate⟩
    | next :: rest =>
      guard (next ≠ start)
      let jump ← total start (· = next)
      let tail ← factorsWith total next rest
      return ⟨(exitRate,jump) :: tail.jumps, tail.finalExit⟩

/-- At each visited particle state, including the final observation, validate
the entire table before using its exit rate. -/
noncomputable def pathFactors (env : Counts → Environment) (table : List (Channel α))
    (rate : Environment → Channel α → Option Rat) (start : Counts) (path : List Counts) :=
  factorsWith (fun n keep => aggregate {env n with counts := n} keep table rate) start path

/-- Even a path with no observed jumps must have a valid exit rate. -/
theorem final_exit (env : Counts → Environment) (table : List (Channel α))
    (rate : Environment → Channel α → Option Rat) (n : Counts) :
    (pathFactors env table rate n []).map Factors.finalExit =
      ExitRates.exitRate {env n with counts := n} table rate := by
  rw [pathFactors, factorsWith]
  unfold ExitRates.exitRate
  cases aggregate {env n with counts := n} (· ≠ n) table rate <;> rfl

/-- An invalid suffix invalidates the entire observed path. -/
theorem invalid_suffix (env : Counts → Environment) (table : List (Channel α))
    (rate : Environment → Channel α → Option Rat) (start next : Counts) (rest : List Counts)
    (invalid : pathFactors env table rate next rest = none) :
    pathFactors env table rate start (next :: rest) = none := by
  unfold pathFactors at invalid ⊢
  rw [factorsWith]
  simp [invalid]

private def atState (p : ParticleUnits.Positive) (env : Counts → Environment) (n : Counts) :=
  {env n with counts := n, p := p}

/-- For every finite state path the two models have the same factors, including
the survival factor after its last jump and the zero exit rate at an absorbing state. -/
theorem finite_path_factors {want native p} (seed : checkInitial want native p = true)
    (source : List (Channel SourceLaw)) (rows : List Match)
    (env : Counts → Environment)
    (accepted : ∀ n, check p (env n).decimal source rows = true)
    (bound : ∀ n, ∀ s ∈ source, BoundLaw (atState p env n) s.law) (path : List Counts) :
    pathFactors (atState p env) (rows.map Prod.snd) emittedRate
        (state (native.map fun (s,a) => (s,p.val * a))) path =
      pathFactors (atState p env) source sourceRate (state want) path := by
  have common : (fun n keep => aggregate (atState p env n) keep (rows.map Prod.snd) emittedRate) =
      fun n keep => aggregate (atState p env n) keep source sourceRate := by
    funext n keep
    exact aggregate_correct (atState p env n) source rows (accepted n) (bound n) keep
  unfold pathFactors
  rw [same_state seed]
  exact congrArg (fun total => factorsWith total (state want) path) common

end MobsPySource.ParticlePaths
