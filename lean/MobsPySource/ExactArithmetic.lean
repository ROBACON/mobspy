import PythonFragment.Semantics

/-! Reduction rules for proofs that select exact rational arithmetic. -/
namespace MobsPySource.ExactArithmetic
open PythonFragment

attribute [scoped simp] floatOperation Arithmetic.calculate FloatOp.exact Arithmetic.power

end MobsPySource.ExactArithmetic
