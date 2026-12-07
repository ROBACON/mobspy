import MobsPy.Stoichiometry
import MobsPy.StochasticRateUnits

/-! Translation validation for a complete finite table of concrete, irreversible
channels in a fixed compartment. Source rules may share their state change. -/
namespace MobsPySource.TransitionRates
open MobsPy MobsPy.ParticleUnits MobsPy.ArithmeticRates MobsPy.StochasticMassAction

deriving instance DecidableEq for MassAction.Reactant
deriving instance DecidableEq for Op
deriving instance DecidableEq for Tree
deriving instance DecidableEq for Number
deriving instance DecidableEq for Mode
deriving instance DecidableEq for Atom

inductive SourceLaw where
  | mass (countBased : Bool) (coefficient : Rat)
  | custom (perVolume : Bool) (expression : Rate)
  deriving DecidableEq

inductive EmittedLaw where
  | mass (formula : MassAction.Expr)
  | custom (formula : Tree String)

structure Channel (Law : Type) where
  reactants : List MassAction.Reactant
  products : Stoichiometry.Side
  law : Law
  deriving DecidableEq

def Channel.reaction (c : Channel α) : Stoichiometry.Reaction :=
  ⟨c.reactants.map (fun r => (r.multiplicity, r.species)), c.products⟩

private def customTree (decimal : Rat → String) (perVolume : Bool) (e : Rate) :=
  let t := lower decimal e
  if perVolume then Tree.binary .mul t (.atom "c1") else t

private def lawOK (rs : List MassAction.Reactant) (p : Positive) (decimal : Rat → String) :
    SourceLaw → EmittedLaw → Bool
  | .mass count k, .mass expr =>
    decide (0 ≤ k) && (if count then RateUnits.checkCount rs (k * p.val ^ RateUnits.order rs / p.val) expr
      else MassAction.check rs k expr)
  | .custom per e, .custom tree => decide (tree = customTree decimal per e)
  | _, _ => false

def channelOK (p : Positive) (decimal : Rat → String) (s : Channel SourceLaw) (e : Channel EmittedLaw) :=
  decide (s.reactants = e.reactants ∧ (s.reactants.map (·.species)).Nodup) &&
    Stoichiometry.sameSide s.products e.products && lawOK s.reactants p decimal s.law e.law

abbrev Match := Channel SourceLaw × Channel EmittedLaw

/-- Each emitted row is paired with a proposed source channel. Compare these
proposals with the independent source inventory, retaining multiplicities. -/
def check (p : Positive) (decimal : Rat → String) (source : List (Channel SourceLaw)) (rows : List Match) :=
  decide ((rows.map Prod.fst).Perm source) && rows.all fun (s,e) => channelOK p decimal s e

structure Environment where
  p : Positive
  v : Positive
  counts : Counts
  parameter : String → Rat
  read : String → Option Rat
  decimal : Rat → String

def Environment.state (env : Environment) := StochasticRateUnits.state env.p env.v env.counts env.parameter

def BoundLaw (env : Environment) : SourceLaw → Prop
  | .mass _ _ => True
  | .custom _ e => env.read "c1" = some env.v.val ∧ Bound env.read env.state env.decimal e

def sourceRate (env : Environment) (s : Channel SourceLaw) : Option Rat :=
  if h : (s.reactants.map (·.species)).Nodup then
    let r : StochasticMassAction.Reaction := ⟨s.reactants, h⟩
    match s.law with
    | .mass count k =>
      let w := if count then k else countCoefficient r k (env.p.val * env.v.val)
      some (combinationRate r w * eligible r env.counts)
    | .custom per e => do
      let value ← e.eval env.state.read
      return StochasticRateUnits.eventRate s.reactants env.counts env.p (StochasticRateUnits.extentRate per env.v value)
  else none

def emittedRate (env : Environment) (e : Channel EmittedLaw) : Option Rat :=
  if h : (e.reactants.map (·.species)).Nodup then
    match e.law with
    | .mass expr => some (correctedFlux ⟨e.reactants, h⟩ env.counts
        (env.p.val * expr.eval (MassAction.symbolValue env.v.val (amounts env.p env.counts))))
    | .custom tree => return StochasticRateUnits.eventRate e.reactants env.counts env.p (← tree.eval env.read)
  else none

private theorem rate_correct (env : Environment) (s : Channel SourceLaw) (e : Channel EmittedLaw)
    (ok : channelOK env.p env.decimal s e = true) (bound : BoundLaw env s.law) :
    emittedRate env e = sourceRate env s := by
  obtain ⟨sides, law⟩ := Bool.and_eq_true_iff.mp ok
  have shape := (Bool.and_eq_true_iff.mp sides).1
  obtain ⟨eq, distinct⟩ := of_decide_eq_true shape
  obtain ⟨rs, ps, k⟩ := s
  obtain ⟨rs', ps', t⟩ := e
  change rs = rs' at eq
  subst rs'
  change (rs.map (·.species)).Nodup at distinct
  let r : StochasticMassAction.Reaction := ⟨rs, distinct⟩
  cases k with
  | mass count k =>
    cases t with
    | custom => contradiction
    | mass expr =>
      have good := (Bool.and_eq_true_iff.mp law).2
      cases count with
      | false => simpa [emittedRate, sourceRate, distinct, r] using
          congrArg some (accepted_concentration_propensity r env.counts k env.p env.v expr good)
      | true => simpa [emittedRate, sourceRate, distinct, r] using
          congrArg some (accepted_count_propensity r env.counts k env.p env.v expr good)
  | custom per expr =>
    cases t with
    | mass => contradiction
    | custom tree =>
      have same : tree = customTree env.decimal per expr := of_decide_eq_true law
      subst tree
      obtain ⟨volume, leaves⟩ := bound
      have inner := lower_correct expr env.state env.decimal env.read volume leaves
      cases val : expr.eval env.state.read <;> cases per <;>
        simp [emittedRate, sourceRate, distinct, customTree, Tree.eval, inner, val, volume,
          Op.apply, StochasticRateUnits.extentRate]

/-- An undefined rate or a positive propensity for a blocked reaction makes the
stochastic model undefined at this state. A zero propensity contributes zero. -/
noncomputable def contribution (n : Counts) (keep : Counts → Prop) (reaction : Stoichiometry.Reaction) (rate : Option Rat) :
    Option Rat := by
  classical
  exact do
    let q ← rate
    if q = 0 then return 0
    guard (0 < q)
    let target ← Stoichiometry.fire reaction n
    return if keep target then q else 0

def sumRates : List (Option Rat) → Option Rat
  | [] => some 0
  | q :: qs => return (← q) + (← sumRates qs)

private theorem sum_perm {xs ys : List (Option Rat)} (perm : xs.Perm ys) : sumRates xs = sumRates ys := by
  induction perm with
  | nil => rfl
  | cons _ _ ih => simp [sumRates, ih]
  | swap x y rest =>
    cases x <;> cases y <;> cases h : sumRates rest <;> simp [sumRates, h] <;> grind
  | trans _ _ h₁ h₂ => exact h₁.trans h₂

/-- Sum the rates of channels leading to selected destinations, validating every
channel even when no destination is selected. -/
noncomputable def aggregate (env : Environment) (keep : Counts → Prop) (table : List (Channel α))
    (rate : Environment → Channel α → Option Rat) :=
  sumRates (table.map fun c => contribution env.counts keep c.reaction (rate env c))

noncomputable def transition (env : Environment) (after : Counts) (table : List (Channel α))
    (rate : Environment → Channel α → Option Rat) := aggregate env (· = after) table rate

theorem aggregate_correct (env : Environment) (source : List (Channel SourceLaw)) (rows : List Match)
    (ok : check env.p env.decimal source rows = true)
    (bound : ∀ s ∈ source, BoundLaw env s.law) (keep : Counts → Prop) :
    aggregate env keep (rows.map Prod.snd) emittedRate = aggregate env keep source sourceRate := by
  obtain ⟨inventory, allGood⟩ := Bool.and_eq_true_iff.mp ok
  have perm := of_decide_eq_true inventory
  let f := fun (s : Channel SourceLaw) => contribution env.counts keep s.reaction (sourceRate env s)
  apply Eq.trans _ (sum_perm (perm.map f))
  unfold aggregate
  congr 1
  simp only [List.map_map]
  apply List.map_congr_left
  intro ⟨s,e⟩ member
  have good := List.all_eq_true.mp allGood (s,e) member
  have fromSource := perm.mem_iff.mp (List.mem_map.mpr ⟨(s,e), member, rfl⟩)
  have rate := rate_correct env s e good (bound s fromSource)
  obtain ⟨shape, products⟩ := Bool.and_eq_true_iff.mp (Bool.and_eq_true_iff.mp good).1
  have sides : Stoichiometry.check s.reaction e.reaction = true := by
    have same := (of_decide_eq_true shape).1
    simp [Stoichiometry.check, Channel.reaction, same, Stoichiometry.sameSide_iff, products]
  simp [f, rate, contribution, Stoichiometry.accepted_fire sides]

/-- For distinct initial and target states this is the off-diagonal generator
entry. The identity also holds for self-firing sums and propagates undefined rates. -/
theorem transition_rates (env : Environment) (source : List (Channel SourceLaw)) (rows : List Match)
    (ok : check env.p env.decimal source rows = true)
    (bound : ∀ s ∈ source, BoundLaw env s.law) (after : Counts) :
    transition env after (rows.map Prod.snd) emittedRate = transition env after source sourceRate :=
  aggregate_correct env source rows ok bound (· = after)

end MobsPySource.TransitionRates
