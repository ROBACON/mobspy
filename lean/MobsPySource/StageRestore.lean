import MobsPySource.ExactArithmetic
import MobsPySource.SpeciesHistory
import MobsPySource.StageSeed

/-! Restoration of a returning species in a discrete, item-based stage. -/
namespace MobsPySource.StageRestore
open scoped MobsPySource.ExactArithmetic
open PythonFragment

abbrev V := Value String
private def restoreFn := pythonFromFile% "../../mobspy/sbml/runner.py" "_restore_stage"
private def factorFn := pythonFromFile% "../../mobspy/units/transfer.py" "amount_factor"
private def particlesFn := pythonFromFile% "../../mobspy/units/transfer.py" "particles_per_amount"

private def valueOf (fn : Function) (args : List V) (g : Globals String := {}) :=
  (call fn args g).map Prod.fst

private def factor (args : List V) := valueOf factorFn args {
  arithmetic := .exact
  functionCall := fun name vs =>
    if name = "particles_per_amount" then valueOf particlesFn vs else none }

private def environment (flag : String) : Globals String where
  arithmetic := .exact
  constants := fun name => if name = "END_FLAG_SPECIES_NAME" then some (.string flag) else none
  toText := some
  fromText := some
  functionCall
    | "mobspy.units.transfer.amount_factor", args => factor args
    | "_stage_seed_amount", [.finiteFloat x, .string src, .string dst, .boolean items] =>
      StageSeed.seed x src dst items
    | _, _ => none

/-- Only fields inspected by the runner are represented. The model's species
dictionary is caller-owned and receives the restored amount. -/
private def context : V := .object "ModelUnitContext" fun field =>
  if field = "substance_unit" then some .noneValue else none

private def model : V := .object "CompiledModelDict" fun field =>
  if field = "model_context" then some context else
  if field = "species_for_sbml" then some .tableRef else none

def stage (method : String) : V := .pair
  (.object "RunSettings" fun f => if f = "simulation_method" then some (.string method) else none)
  model

private theorem factor_items : factor [context, context] = some (.finiteFloat 1) := by
  simp [factor, valueOf, factorFn, particlesFn, context, call, initial, eval, exec,
    Frame.bind, scalar, guard, show mkRat 1 1 = 1 by decide, Rat.div_def,
    Rat.mul_inv_cancel _ (by decide : (1 : Rat) ≠ 0)]

/-- Observe the target species dictionary after executing the entire Python function. -/
def restore (stages : List V) (index : Nat) (keys : List (String × String))
    (history : SpeciesHistory.History) (initial : SpeciesHistory.History) (flag : String) :=
  (call restoreFn [.readTable history, model, .table (keys.map fun (k, n) => (k, .string n)),
    .integer index, .list stages] (environment flag) initial).map fun (_, f) => f.tableValues

/-- The receiving stage and the history established before it. Methods are
ASCII identifiers, as accepted by the public simulation settings. -/
structure Target where
  stages : List V
  index : Nat
  inside : index < stages.length
  method : String
  current : stages[index]? = some (stage method)
  ascii : ∀ c ∈ method.toList, c.toNat < 128
  discrete : StageSeed.discrete method.toLower = true
  history : SpeciesHistory.History
  flag : String

/-- Each row specifies one entry of the concrete inventory and the write it
requires. A new species keeps its submitted value. -/
structure Row where
  key : String
  name : String
  write : Option V

inductive Valid (t : Target) : Row → Prop where
  | flag (name) : Valid t ⟨t.flag, name, some (.integer 0)⟩
  | newSpecies (key name) (concrete : key ≠ t.flag) (missing : t.history name = none) :
      Valid t ⟨key, name, none⟩
  | returning (key name) (concrete : key ≠ t.flag) (i : Nat) (earlier : i < t.index)
      (method : String) (source : t.stages[i]? = some (stage method))
      (ascii : ∀ c ∈ method.toList, c.toNat < 128) (x : Rat)
      (saved : t.history name = some (.pair (.finiteFloat x) (.integer i))) :
      Valid t ⟨key, name, some (.integer
        (if StageSeed.discrete method.toLower then roundEven x else truncateInt x))⟩

def Row.apply (r : Row) (h : SpeciesHistory.History) : SpeciesHistory.History :=
  match r.write with
  | none => h
  | some v => fun k => if k = r.key then some v else h k

private def body : Stmt := match restoreFn.body with
  | .seq _ (.seq _ (.seq _ (.seq _ (.loopItems _ _ _ b)))) => b
  | _ => .skip

private structure Ready (t : Target) (f : Frame String) : Prop where
  globals : f.globals = environment t.flag
  modelArg : f.locals "model" = some model
  target : f.locals "target" = some context
  method : f.locals "target_method" = some (.string t.method.toLower)
  items : f.locals "target_uses_items" = some (.boolean true)
  history : f.locals "history" = some (.readTable t.history)
  flag : f.locals "END_FLAG_SPECIES_NAME" = some (.string t.flag)
  stages : f.locals "stages" = some (.list t.stages)
  index : f.locals "stage" = some (.integer t.index)
  factors : f.locals "factors" = some (.intTableRef 0)
  seed : f.locals "_stage_seed_amount" = none
  factor : f.locals "mobspy.units.transfer.amount_factor" = none
  cache : ∀ i, f.intTables 0 i = none ∨ f.intTables 0 i = some (.finiteFloat 1)

private def visit (f : Frame String) (r : Row) :=
  exec body ((f.bind "key" (.string r.key)).bind "name" (.string r.name))

private theorem visit_correct (t : Target) (f : Frame String) (ok : Ready t f)
    (r : Row) (valid : Valid t r) :
    ∃ next, visit f r = some next ∧ Ready t next ∧ next.tableValues = r.apply f.tableValues := by
  obtain ⟨g, m, dst, dm, items, h, flag, stages, idx, factors, seed, factor, cache⟩ := ok
  have factorOK := factor_items
  unfold context at factorOK
  cases valid with
  | flag name =>
    simp [visit, body, restoreFn, exec, eval, Frame.bind, m, flag, model, Row.apply]
    exact ⟨g, m, dst, dm, items, h, flag, stages, idx, factors, seed, factor, cache⟩
  | newSpecies key name ne missing =>
    simp [visit, body, restoreFn, exec, eval, Frame.bind, flag, h, ne, missing, Row.apply]
    exact ⟨g, m, dst, dm, items, h, flag, stages, idx, factors, seed, factor, cache⟩
  | returning key name ne i earlier method source ascii x saved =>
    have inside := Nat.lt_trans earlier t.inside
    have diff : ((i : Int) : Rat) ≠ ((t.index : Int) : Rat) := by
      exact_mod_cast (Nat.ne_of_lt earlier)
    have result := StageSeed.seed_eq x method.toLower t.method.toLower true
    simp only [t.discrete, Bool.and_self, ite_true] at result
    rcases cache i with hit | hit <;>
      simp [visit, body, restoreFn, exec, eval, Frame.bind, g, m, dst, dm, items, h, flag,
        stages, idx, factors, seed, factor, context, model, ne, saved, environment,
        listIndex_nat inside, source, stage, eq_true ascii, scalar, diff, factorOK, result,
        show listIndex 2 1 = some 1 by decide, Rat.mul_one, guard, Row.apply, hit] <;> constructor
    all_goals try first | assumption | rfl
    intro k
    by_cases eq : k = (i : Int) <;> simp [eq, cache]

private theorem walk (t : Target) (rs : List Row) (valid : ∀ r ∈ rs, Valid t r)
    (f : Frame String) (ok : Ready t f) :
    ∃ last, rs.foldlM visit f = some last ∧
      last.tableValues = rs.foldl (fun h r => r.apply h) f.tableValues := by
  induction rs generalizing f with
  | nil => exact ⟨f, rfl, rfl⟩
  | cons r rs ih =>
    obtain ⟨next, ran, ready, values⟩ := visit_correct t f ok r (valid r (by simp))
    obtain ⟨last, rest, final⟩ := ih (fun s hs => valid s (List.mem_cons_of_mem _ hs)) next ready
    exact ⟨last, by simpa [List.foldlM_cons, ran] using rest, by simpa [values] using final⟩

/-- Execute the whole restore loop for any finite target inventory. Each
returning species uses the method and amount of its own last active stage,
including when another species has already populated the conversion cache. -/
theorem restore_all (t : Target) (rs : List Row) (valid : ∀ r ∈ rs, Valid t r)
    (initial : SpeciesHistory.History) :
    restore t.stages t.index (rs.map fun r => (r.key, r.name)) t.history initial t.flag =
      some (rs.foldl (fun h r => r.apply h) initial) := by
  let keys := rs.map fun r => (r.key, Value.string r.name)
  let args : List V := [.readTable t.history, model, .table keys, .integer t.index, .list t.stages]
  let start := PythonFragment.initial restoreFn args (environment t.flag) initial
  let setup := (((start.bind "target" context).bind "target_method" (.string t.method.toLower)).bind
    "target_uses_items" (.boolean true)).bind "factors" (.intTableRef 0)
  let f : Frame String := {setup with nextAddress := 1, intTables := fun _ _ => none}
  have ok : Ready t f := by constructor <;> intros <;> first | rfl | exact Or.inl rfl
  obtain ⟨last, ran, values⟩ := walk t rs valid f ok
  have loop : keys.foldlM (fun st (k, v) => exec body ((st.bind "key" (.string k)).bind "name" v)) f
      = some last := by
    simp only [keys, List.foldlM_map]
    exact ran
  unfold restore call
  simp only [List.map_map]
  change ((exec restoreFn.body start >>= fun st => some (Value.noneValue, st)).map (fun p => p.2.tableValues)) = _
  have full : exec restoreFn.body start = some last := by
    simpa [start, args, setup, f, restoreFn, PythonFragment.initial, exec, eval, Frame.bind,
      environment, stage, model, context, listIndex_nat t.inside, t.current, eq_true t.ascii,
      body, guard] using loop
  rw [full]
  exact congrArg some values

private theorem other_keys (rs : List Row) (key : String) (different : ∀ r ∈ rs, key ≠ r.key)
    (h : SpeciesHistory.History) :
    (rs.foldl (fun acc r => r.apply acc) h) key = h key := by
  induction rs generalizing h with
  | nil => rfl
  | cons r rs ih =>
    rw [List.foldl_cons, ih (fun row mem => different row (List.mem_cons_of_mem _ mem))]
    have distinct := different r (by simp)
    cases hw : r.write <;> simp [Row.apply, hw, distinct]

/-- At the last active stage, the backend reports concentration n / V. For
any positive V and any number of absent stages, the returning stochastic
species is seeded with n items. Positive target volumes W therefore describe
the same physical amount at concentration n / W. The other target species
may precede or follow this one and may share its source stage. -/
theorem count_after_gap (prior gap : List SpeciesHistory.Stage) (s : SpeciesHistory.Stage)
    (t : Target) (key name : String) (concrete : key ≠ t.flag)
    (n : Nat) (positive : 0 < s.volume) (submitted : Rat) (samples : List Rat)
    (active : s.submitted.lookup name = some submitted)
    (reported : s.reported.lookup name = some samples)
    (terminal : samples.getLast? = some ((n : Rat) / s.volume))
    (absent : ∀ g ∈ gap, g.submitted.lookup name = none)
    (earlier : s.index < t.index) (method : String)
    (source : t.stages[s.index]? = some (stage method))
    (ascii : ∀ c ∈ method.toList, c.toNat < 128) (discrete : StageSeed.discrete method.toLower = true)
    (h initial : SpeciesHistory.History) :
    ∃ history, (prior ++ s :: gap).foldlM SpeciesHistory.record h = some history ∧
      ∀ left right : List Row,
        (∀ r ∈ left ++ right, Valid {t with history} r) →
        (∀ r ∈ right, key ≠ r.key) →
        ((restore t.stages t.index ((left.map fun r => (r.key, r.name)) ++
          (key, name) :: right.map fun r => (r.key, r.name)) history initial t.flag)
          >>= fun amounts => amounts key) = some (.integer n) := by
  obtain ⟨history, ran, saved⟩ := SpeciesHistory.recorded_before_return prior gap s h
    name submitted _ samples active reported terminal absent
  rw [Rat.div_mul_cancel (Rat.ne_of_gt positive)] at saved
  refine ⟨history, ran, ?_⟩
  intro left right valid fresh
  let row : Row := ⟨key, name, some (.integer n)⟩
  have rounded : roundEven (n : Rat) = (n : Int) := by
    apply MobsPy.StageTransfer.recover_count <;> simp only [Rat.intCast_natCast] <;> grind
  have thisRow : Valid {t with history} row := by
    simpa [row, discrete, rounded] using
      (Valid.returning (t := {t with history}) key name concrete _ earlier method source ascii _ saved)
  have every : ∀ r ∈ left ++ row :: right, Valid {t with history} r := by
    intro r mem
    rcases List.mem_append.mp mem with l | tail
    · exact valid r (List.mem_append_left _ l)
    · rcases List.mem_cons.mp tail with eq | rgt
      · exact eq ▸ thisRow
      · exact valid r (List.mem_append_right _ rgt)
  have restored := restore_all {t with history} (left ++ row :: right) every initial
  simp only [List.map_append, List.map_cons, List.foldl_append, List.foldl_cons] at restored
  rw [restored]
  change (right.foldl (fun (h : SpeciesHistory.History) (r : Row) => r.apply h) _) key = _
  rw [other_keys right key fresh]
  simp [Row.apply, row]

end MobsPySource.StageRestore
