import MobsPy.FamilyCartesian
import MobsPy.Identifier
import MobsPy.ParticleUnits

/-! Source declarations for finite families. Axes are in identifier order and
their first label is the default. Queries contain at most one label per axis. -/
namespace MobsPy.FamilyModel
open ParticleUnits

structure Axis where
  name : String
  labels : List String

structure Stock where
  name : String
  ancestors : List String
  axes : List Axis

abbrev Query := List (String × String)

structure Variant where
  owner : String
  coordinates : Query
  deriving DecidableEq

def Variant.id (v : Variant) := Identifier.encode v.owner (v.coordinates.map Prod.snd)

def allowed (labels : List String) (requested : Option String) :=
  requested.elim labels (fun label => [label])

def variants (s : Stock) (query : Query) (all : Bool) : List Variant :=
  let pools := s.axes.map fun a =>
    let labels := allowed (if all then a.labels else a.labels.take 1) (query.lookup a.name)
    labels.map fun x => (a.name,x)
  (assignments pools).map (Variant.mk s.name)

def Stock.valid (s : Stock) : Bool :=
  decide (s.axes.map Axis.name).Nodup && s.axes.all fun a =>
    !a.labels.isEmpty && decide a.labels.Nodup

def Stock.accepts (s : Stock) (query : Query) : Bool :=
  decide (query.map Prod.fst).Nodup && query.all fun (axis,label) =>
    s.axes.any fun a => a.name == axis && a.labels.contains label

structure Reactant where
  family : String
  query : Query
  copies : Nat

def candidates (stocks : List Stock) (r : Reactant) :=
  (stocks.filter fun s => r.family ∈ s.ancestors).flatMap fun s => variants s r.query true

def slots (stocks : List Stock) (rs : List Reactant) :=
  rs.flatMap fun r => List.replicate r.copies (candidates stocks r)

/-- Each slot first selects an inheriting owner, then a set of coordinates
for that owner. Repeated slots retain those two levels of choice. -/
def ownerPools (stocks : List Stock) (rs : List Reactant) :=
  rs.flatMap fun r => List.replicate r.copies
    ((stocks.filter fun s => r.family ∈ s.ancestors).map fun s => variants s r.query true)

theorem family_occurrences (stocks : List Stock) (rs : List Reactant) :
    ((assignments (ownerPools stocks rs)).flatMap assignments).Perm (assignments (slots stocks rs)) := by
  simpa only [ownerPools, slots, candidates, List.map_flatMap, List.map_replicate,
    ← List.flatMap_def, Function.comp_def] using assignments_flatten (ownerPools stocks rs)

/-- An ordered selection occurs exactly when each occurrence belongs to its own pool. -/
theorem selection_iff (stocks : List Stock) (rs : List Reactant) (xs : List Variant) :
    xs ∈ assignments (slots stocks rs) ↔ Fits (slots stocks rs) xs := mem_assignments

private theorem variants_unique (s : Stock) (q : Query) (valid : s.valid = true) :
    (variants s q true).Nodup := by
  apply List.Pairwise.map _ (fun _ _ h eq => h (congrArg Variant.coordinates eq)) (nodup_assignments ?_)
  intro pool hp
  obtain ⟨axis, member, rfl⟩ := List.mem_map.mp hp
  apply List.Pairwise.map (R := fun (x y : String) => x ≠ y) _ (fun _ _ h eq => h (congrArg Prod.snd eq))
  have distinct := of_decide_eq_true ((Bool.and_eq_true_iff.mp
    (List.all_eq_true.mp (Bool.and_eq_true_iff.mp valid).2 axis member)).2)
  cases q.lookup axis.name with
  | none => exact distinct
  | some _ => simp [allowed]

private theorem variant_owner {s : Stock} {q : Query} {v : Variant} (h : v ∈ variants s q true) :
    v.owner = s.name := by
  obtain ⟨_,_,rfl⟩ := List.mem_map.mp h
  rfl

theorem candidates_unique (stocks : List Stock) (r : Reactant)
    (names : (stocks.map Stock.name).Nodup) (valid : ∀ s ∈ stocks, s.valid = true) :
    (candidates stocks r).Nodup := by
  apply List.pairwise_flatMap.mpr
  constructor
  · intro s hs
    exact variants_unique s _ (valid s (List.mem_filter.mp hs).1)
  · have different : stocks.Pairwise (fun a b => a.name ≠ b.name) := List.pairwise_map.mp names
    apply (different.filter _).imp
    intro a b h x hx y hy eq
    exact h ((variant_owner hx).symm.trans ((congrArg Variant.owner eq).trans (variant_owner hy)))

theorem selections_unique (stocks : List Stock) (rs : List Reactant)
    (names : (stocks.map Stock.name).Nodup) (valid : ∀ s ∈ stocks, s.valid = true) :
    (assignments (slots stocks rs)).Nodup := by
  apply nodup_assignments
  intro pool hp
  obtain ⟨r, _, h⟩ := List.mem_flatMap.mp hp
  exact List.eq_of_mem_replicate h ▸ candidates_unique stocks r names valid

/-- A matched product inherits the selected parent and replaces the named coordinates. -/
def repaint (v : Variant) (query : Query) : Variant :=
  {v with coordinates := v.coordinates.map fun (a,x) => (a,(query.lookup a).getD x)}

inductive Amount where
  | particles (n : Nat)
  | concentration (value : Rat) -- native substance units per native volume

def Amount.particlesAt (p v : Positive) : Amount → Rat
  | .particles n => n
  | .concentration c => p.val * (v.val * c)

structure Seed where
  owner : String
  query : Query
  wildcard : Bool
  amount : Amount

def Seed.matches (v : Variant) (stocks : List Stock) (s : Seed) : Bool :=
  stocks.any fun stock => stock.name == s.owner && (variants stock s.query s.wildcard).contains v

/-- The last matching specific assignment wins, otherwise the last matching
wildcard wins. An unassigned species starts with zero particles. -/
def initial (stocks : List Stock) (seeds : List Seed) (x : Variant) (p v : Positive) : Rat :=
  let latest := fun (wild : Bool) => seeds.reverse.find? fun s => s.wildcard == wild && s.matches x stocks
  ((latest false).orElse fun _ => latest true).elim 0 fun s => s.amount.particlesAt p v

def expected (stocks : List Stock) (seeds : List Seed) (p v : Positive) :=
  (stocks.flatMap fun s => variants s [] true).map fun x => (x.id, initial stocks seeds x p v)

def checkInitial (want native : List (String × Rat)) (p : Positive) : Bool :=
  decide (want.map Prod.fst).Nodup &&
    want.all (fun (_,n) => decide (n = (n.floor.toNat : Rat))) &&
    decide ((native.map fun (s,a) => (s,p.val * a)).Perm want)

/-- Acceptance accounts for every emitted species, including zeroes, with no
missing or duplicate names. Every native amount represents a whole particle count. -/
theorem checked_initial {want native p} (ok : checkInitial want native p = true) :
    (want.map Prod.fst).Nodup ∧ (∀ s n, (s,n) ∈ want → n = (n.floor.toNat : Rat)) ∧
    (native.map (fun (s,a) => (s,p.val * a))).Perm want := by
  obtain ⟨first,last⟩ := Bool.and_eq_true_iff.mp ok
  obtain ⟨names,valid⟩ := Bool.and_eq_true_iff.mp first
  exact ⟨of_decide_eq_true names, fun s n h => of_decide_eq_true (List.all_eq_true.mp valid (s,n) h),
    of_decide_eq_true last⟩

end MobsPy.FamilyModel
