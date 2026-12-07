import MobsPy.FamilyModel
import MobsPySource.TransitionRates

/-! Generate source channels from family declarations independently of the SBML
table. Within each family, default products take successive parents cyclically. -/
namespace MobsPySource.FamilyNetwork
open MobsPy MobsPy.FamilyModel TransitionRates

structure Product where
  family : String
  query : Query
  copies : Nat

structure FamilyRule where
  reactants : List FamilyModel.Reactant
  products : List Product
  law : SourceLaw

def validDeclarations (stocks : List Stock) (rules : List FamilyRule) (seeds : List Seed) : Bool :=
  let hasFamily := fun family query =>
    let owners := stocks.filter fun s => family ∈ s.ancestors
    !owners.isEmpty && owners.all fun s => s.accepts query
  decide (stocks.map Stock.name).Nodup && stocks.all Stock.valid &&
    (seeds.all fun seed => stocks.any fun s => s.name == seed.owner && s.accepts seed.query) &&
    rules.all fun rule =>
      (rule.reactants.all fun r => r.copies > 0 && hasFamily r.family r.query) &&
      rule.products.all fun p => p.copies > 0 && hasFamily p.family p.query &&
        rule.reactants.any fun r => r.family == p.family

private def products (rs : List (String × Variant)) : List Product → List String → Option (List String)
  | [], _ => some []
  | p :: ps, past => do
    let parents := (rs.filter fun r => r.1 == p.family).map Prod.snd
    guard (!parents.isEmpty)
    let parent ← parents[past.count p.family % parents.length]?
    return (repaint parent p.query).id :: (← products rs ps (p.family :: past))

def channels (stocks : List Stock) (rule : FamilyRule) : Option (List (Channel SourceLaw)) :=
  let families := rule.reactants.flatMap fun r => List.replicate r.copies r.family
  let ps := rule.products.flatMap fun p => List.replicate p.copies p
  (assignments (slots stocks rule.reactants)).mapM fun xs => do
    let ids := xs.map Variant.id
    let dest ← products (families.zip xs) ps []
    return ⟨ids.eraseDups.map (fun s => ⟨s, ids.count s⟩),
      dest.eraseDups.map (fun s => (dest.count s,s)), rule.law⟩

def matchRows (p : ParticleUnits.Positive) (source : List (Channel SourceLaw))
    (emitted : List (Channel EmittedLaw)) : Option (List Match) :=
  emitted.mapM fun e => do
    let s ← source.find? fun s => channelOK p toString s e
    return (s,e)

theorem matched_export {p source emitted rows} (matched : matchRows p source emitted = some rows) :
    rows.map Prod.snd = emitted := by
  induction emitted generalizing rows with
  | nil => simpa [matchRows] using congrArg (Option.map (List.map Prod.snd)) matched.symm
  | cons e rest ih =>
    unfold matchRows at matched
    simp only [List.mapM_cons] at matched
    cases head : source.find? (fun s => channelOK p toString s e) <;>
      simp [head] at matched
    rename_i s
    change (matchRows p source rest).bind (fun tail => some ((s,e) :: tail)) = some rows at matched
    cases tail : matchRows p source rest with
    | none => simp [tail] at matched
    | some xs =>
      simp [tail] at matched
      subst rows
      simp [ih tail]

/-- Once the generated inventory passes the complete multiset check, the
family model and its emitted table have equal transition rates at every bound state. -/
theorem family_transition_rates (stocks : List Stock) (rule : FamilyRule) (source : List (Channel SourceLaw))
    (generated : channels stocks rule = some source) (env : Environment) (rows : List Match)
    (emitted : List (Channel EmittedLaw)) (matched : matchRows env.p source emitted = some rows)
    (ok : check env.p env.decimal source rows = true) (bound : ∀ s ∈ source, BoundLaw env s.law)
    (after : StochasticMassAction.Counts) :
    (channels stocks rule).bind (fun cs => transition env after cs sourceRate) =
      transition env after emitted emittedRate := by
  rw [← matched_export matched, generated, Option.bind_some, transition_rates env source rows ok bound]

end MobsPySource.FamilyNetwork
