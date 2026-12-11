import Std

/- Independent arithmetic sublemmas. All distances in the last calculation
   refer to the explicit observable evaluated by r3_joint.py. -/
namespace PC657R3

set_option maxRecDepth 10000
set_option maxHeartbeats 2000000

def middle (a b c d : Nat) : Nat :=
  ((List.range 5).flatMap fun u => (List.range 5).filter fun v =>
    u != 0 && v != 0 && u != v && u != a && u != c && v != b && v != d).length

theorem sharpMinor :
    [middle 1 2 1 2, middle 1 2 2 1, middle 2 1 1 2, middle 2 1 2 1] =
    [7, 2, 2, 7] := by decide

-- After normalizing the smallest likelihood ratio to 1, write its mean
-- as a/b. Clearing denominators in the chord estimate gives this inequality.
theorem chordBound (a b : Int) : 9*(49*b-4*a)*(a-b) ≤ 225*a*b := by
  have h := Int.sq_nonneg (2*a-7*b)
  grind

theorem telescopingCoefficient (m : Nat) :
    9*(36*m+189) = 5*(36*(m+1)+189) + 9*(16*m+64) := by omega

def c0 : Rat := 999970 / 1000000
def rho : Rat := 5 / 9
def beta : Rat := 7 / 8
def endExcess : Rat :=
  12*(16-c0) + 3*((36*4+189)*rho^4 + 56*c0*beta^3)
def area : Rat := 2 * 2^25
def surfaceCeiling : Rat := area*c0 + 4*400 + 4*16
def tilt : Rat := 1000001 / 1000000

theorem tailCost : 2*(1+2*rho/(1-rho)) = 7 := by decide +kernel
theorem endValue : endExcess = 120592841777 / 311040000 ∧ endExcess < 400 := by decide +kernel
theorem surfaceValue : surfaceCeiling = 209714108544 / 3125 := by decide +kernel
theorem ordinaryMargin : area-surfaceCeiling = 1091456 / 3125 := by decide +kernel
theorem weightedMargin :
    area-tilt*surfaceCeiling = 13777217054 / 48828125 ∧ 0 < area-tilt*surfaceCeiling := by decide +kernel

structure BlockRow where
  zOld : Nat
  sumOld : Nat
  zNew : Nat
  sumNew : Nat

-- Sorted by (x,y) anchor. The independent replay requires these sixteen
-- integer rows to match the counts calculated from the patch exactly.
def rows : List BlockRow := [
  ⟨276973, 1975156, 217201, 1392748⟩,
  ⟨400962, 2210891, 316507, 1520737⟩,
  ⟨177756, 941581, 171765, 792954⟩,
  ⟨146174, 822057, 140925, 687781⟩,
  ⟨214930, 1274706, 213352, 1105129⟩,
  ⟨197138, 1160417, 196232, 1006724⟩,
  ⟨291636, 1847095, 268032, 1497413⟩,
  ⟨180795, 1066250, 169120, 869801⟩,
  ⟨199182, 1339955, 181799, 1085399⟩,
  ⟨116945, 745021, 108478, 607769⟩,
  ⟨322860, 2420807, 279317, 1886112⟩,
  ⟨218164, 1436191, 189345, 1103914⟩,
  ⟨253888, 1546323, 234881, 1246857⟩,
  ⟨241691, 1609488, 224088, 1314983⟩,
  ⟨116821, 788196, 151233, 902542⟩,
  ⟨121812, 864577, 156202, 989085⟩]

def score (r : BlockRow) : Rat :=
  (r.sumOld : Rat)/r.zOld - (r.sumNew : Rat)/r.zNew
def jointGain : Rat := (rows.map score).foldl (· + ·) 0

theorem validCounts : rows.length = 16 ∧
    rows.all (fun r => r.zOld > 0 && r.zNew > 0) = true ∧
    ((rows.map fun r => r.zOld + r.zNew).sum = 6696204) := by decide

theorem strictDual : (1 : Rat) + 1/720000 < (1152-12+jointGain)/1152 := by decide +kernel

#print axioms sharpMinor
#print axioms chordBound
#print axioms telescopingCoefficient
#print axioms tailCost
#print axioms endValue
#print axioms surfaceValue
#print axioms ordinaryMargin
#print axioms weightedMargin
#print axioms validCounts
#print axioms strictDual

end PC657R3
