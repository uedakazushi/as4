# Proposed continuation after runtime recovery

This is a plan, not a verified theorem or completed experiment. No claim beyond
the 592 claims at ebf3127 is added here. The execution environment was still offline
at 2026-10-30 20:23 UTC; its task context said starting. GitHub saving is available.

## Complete the canonical II x-line polynomial calculation

The earlier logged 2604 exact QQ calculation established the two square
necessities in the reduced basis, but its literal witness file was not yet
published. Recover it or run reproduce_x_line_square_necessities.py --run-qq.

Do not run another dense unrestricted symbolic Groebner computation unchanged.
Use the parameter as an extra polynomial coefficient coordinate and a C3
character condition. For a target z^r*P*q whose character is c, sources are
original Pf8*v_j*z^k with k<=d and
  (sum(frame_weights[Pf_indices])+top_weight[j]-k) % 3 == c.
Each identity is then an ordinary constant-rational linear system. With d=2
the successful square block had5940sources,6574coefficient-columns,rank3637.
The selected finite-field minor is only a discovery aid. Solve overQQ, verify
EVERY original polynomial coefficient, and preserve literal rational witnesses.

The interrupted2606 tested all guessed quadrics in character2 with
r=(character(q)-2)%3. Its result is UNKNOWN. The target list may unnecessarily
add high-parameter-degree columns and increase memory. Instead:
- Build columns from sources ONLY. If a target has a nonzero coefficient outside
  their support, mark it outside the ansatz immediately.
- Filter targets whose parameter degree exceeds max source degree before building
  dense matrices. This is an ansatz limitation, not mathematical nonmembership.
- Run one large matrix process at a time. Do not assume the old runtime failure
  was caused by memory; no root cause is known.
- Prefer z*P*q and split targets into their actual characters character(q)-1.
  Forcing every target into character2 can add two powers of z and lose a
  low-degree witness unnecessarily. In particular, a primitive quadratic
  nonzero at the AS base cannot satisfy P*q in the original polynomial ideal
  at z=0; a positive z multiplier is needed.
- Transform the guessed quadrics using the exact old-to-reduced basis T first.
  Guesses from x=1,2 are NOT necessary equations until exact QQ identities pass.

Before proving dozens of targets, identify a sufficient small subset:
if some guessed quadrics have polynomial GF witness membership, search for
  z^m P = sum polynomial_in_z_times_linear_in_v * q_alpha.
This is a much smaller degree-three-in-v coefficient problem (364 v monomials).
Try bounded z degrees and the same character filter. If an exact QQ identity
exists with m>=0 and all q_alpha have actual QQ Pfaffian witnesses with z-power
multipliers, then on z!=0,P!=0 all q_alpha vanish, forcing P=0: contradiction.
That would exclude the ENTIRE nonzero x-line without exceptional denominator
roots. It has NOT been proved. A generic QQ(z) identity with other denominator
factors would require separate closed-fiber analysis.

## Possible application to generic canonical III

This is a proposed computation, not an established improvement. Generic III had
a J-character5+7 kernel and a degree<=1 polynomial basis (checkpoint2557).
Previous Laurent-unit elimination and univariate-module attempts failed boundedly.

Try adding the semilinear involution H=diag(1,-1,1,-1), which sends the balanced
parameter z to -z. JH=-HJ on V, but their actions commute on degree-two tensors.
A joint frame can be constructed:
- Symmetric J basis q0+q3,q1,q2-q4,Qsym(z),q0-q3,q2+q4 has H signs
  minus,minus,plus,minus,minus,plus, where H Qsym(z)=-Qsym(-z).
- J-plus wedges w(p0,p1),w(m0,m1) are exchanged with a minus sign by H;
  their sum/difference diagonalize H.
- J-minus wedges w(p0,m0),w(p1,m1) have H sign minus; the other pair
  w(p0,m1),w(p1,m0) is exchanged with plus sign, so use sum/difference.

The existing weak-Popov basis is not automatically an H eigenbasis.
Consider full column-Popov reduction within J characters, with monic leading
entries and all off-diagonal pivot-row degrees reduced. A canonical polynomial
module basis stable under the semilinear involution may diagonalize H.
This inference must be checked directly: verify the full66 kernel entries under
z -> -z and the joint frame signs. Do not assert diagonalization from the plan.

If verified, fixed J and total H parity give four blocks. Parameter-power
multipliers enter H parity. A bounded coefficient-degree2 polynomial identity
problem may then have a size comparable to the successful II calculation.
Transform all old root/square targets through the FULL basis/frame changes,
clear only justified parameter powers, and verify complete original QQ identities.
Use them to attempt the remaining four-variable P-unit cover. Candidate families
already known for III are uniformly nonAS, but ambient coverage is OPEN.
Closed lambda=2,+1,-1 AS-empty theorems remain valid.

## Saving and resumption
Keep all accepted changes on main with normal fast-forward updates, no agents.
The latest runtime recovery commit may be ahead of the old local main; inspect
remote and local state and preserve uncommitted WIP before reconciling.
The CLI GH_TOKEN is invalid; connected GitHub blob/tree/commit tools work.
No user token or environment authentication update is necessary for saving.
