# Round 3 log

At five points, factoring the pole product and reusing contractions reduced the previous 91 operations to 85. At six points, reusing Mandelstam channels and shared subexpressions in the NMHV quartic reduced the momentum circuit from 3,449 operations to 2,944.

For the checker-format export, each infix assignment became one prefix instruction and every momentum component received its checker name. The separate 2,935-operation trial uses local Weyl names such as `l00r`, which corresponds to the checker spelling `la1_1r`. Both published programs use only momentum inputs.

The comparison used the Issue 12 gist at revision `62fdaeeb2ad645a8655c665376d985310e56119e`. Each submitted program passed strict operand, opcode, arity and SSA checks and agreed with its reference on 20 seeded physical events without rescaling.
