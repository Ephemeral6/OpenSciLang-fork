import Ramp.Link
import Ramp.Part0
import Ramp.Part1
import Ramp.Part2
import Ramp.Part3
import Ramp.Part4
import Ramp.Part5
import Ramp.Part6
import Ramp.Part7
import Ramp.Part8
import Ramp.Part9
import Ramp.Part10
import Ramp.Part11
import Ramp.Part12
import Ramp.Part13
import Ramp.Part14
import Ramp.Part15
import Ramp.Part16
import Ramp.Part17
import Ramp.Part18
import Ramp.Part19
import Ramp.Part20
import Ramp.Part21
import Ramp.Part22
import Ramp.Part23
import Ramp.Part24
import Ramp.Part25
import Ramp.Part26
import Ramp.Part27
import Ramp.Part28
import Ramp.Part29
import Ramp.Part30
import Ramp.Part31
import Ramp.Part32
import Ramp.Part33
import Ramp.Part34
import Ramp.Part35
import Ramp.Part36
import Ramp.Part37
import Ramp.Part38
import Ramp.Part39

namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

lemma st0 : At 3 a0 b0 c0 d0 := initial
lemma span0 : Covers 2 22 := by
  have h := st0.cells 10 (by decide) (by decide) (by decide) run0
  norm_num at h
  exact h

lemma st1 : At 23 a1 b1 c1 d1 := st0.next 10 (by decide) (by decide) link0
lemma span1 : Covers 22 42 := by
  have h := st1.cells 10 (by decide) (by decide) (by decide) run1
  norm_num at h
  exact h

lemma st2 : At 43 a2 b2 c2 d2 := st1.next 10 (by decide) (by decide) link1
lemma span2 : Covers 42 62 := by
  have h := st2.cells 10 (by decide) (by decide) (by decide) run2
  norm_num at h
  exact h

lemma st3 : At 63 a3 b3 c3 d3 := st2.next 10 (by decide) (by decide) link2
lemma span3 : Covers 62 82 := by
  have h := st3.cells 10 (by decide) (by decide) (by decide) run3
  norm_num at h
  exact h

lemma st4 : At 83 a4 b4 c4 d4 := st3.next 10 (by decide) (by decide) link3
lemma span4 : Covers 82 102 := by
  have h := st4.cells 10 (by decide) (by decide) (by decide) run4
  norm_num at h
  exact h

lemma st5 : At 103 a5 b5 c5 d5 := st4.next 10 (by decide) (by decide) link4
lemma span5 : Covers 102 122 := by
  have h := st5.cells 10 (by decide) (by decide) (by decide) run5
  norm_num at h
  exact h

lemma st6 : At 123 a6 b6 c6 d6 := st5.next 10 (by decide) (by decide) link5
lemma span6 : Covers 122 142 := by
  have h := st6.cells 10 (by decide) (by decide) (by decide) run6
  norm_num at h
  exact h

lemma st7 : At 143 a7 b7 c7 d7 := st6.next 10 (by decide) (by decide) link6
lemma span7 : Covers 142 162 := by
  have h := st7.cells 10 (by decide) (by decide) (by decide) run7
  norm_num at h
  exact h

lemma st8 : At 163 a8 b8 c8 d8 := st7.next 10 (by decide) (by decide) link7
lemma span8 : Covers 162 182 := by
  have h := st8.cells 10 (by decide) (by decide) (by decide) run8
  norm_num at h
  exact h

lemma st9 : At 183 a9 b9 c9 d9 := st8.next 10 (by decide) (by decide) link8
lemma span9 : Covers 182 202 := by
  have h := st9.cells 10 (by decide) (by decide) (by decide) run9
  norm_num at h
  exact h

lemma group0 : Covers 2 202 := (Covers.join (Covers.join (Covers.join span0 span1) (Covers.join span2 (Covers.join span3 span4))) (Covers.join (Covers.join span5 span6) (Covers.join span7 (Covers.join span8 span9))))

end Ramp.Cert

namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

lemma st10 : At 203 a10 b10 c10 d10 := st9.next 10 (by decide) (by decide) link9
lemma span10 : Covers 202 222 := by
  have h := st10.cells 10 (by decide) (by decide) (by decide) run10
  norm_num at h
  exact h

lemma st11 : At 223 a11 b11 c11 d11 := st10.next 10 (by decide) (by decide) link10
lemma span11 : Covers 222 242 := by
  have h := st11.cells 10 (by decide) (by decide) (by decide) run11
  norm_num at h
  exact h

lemma st12 : At 243 a12 b12 c12 d12 := st11.next 10 (by decide) (by decide) link11
lemma span12 : Covers 242 262 := by
  have h := st12.cells 10 (by decide) (by decide) (by decide) run12
  norm_num at h
  exact h

lemma st13 : At 263 a13 b13 c13 d13 := st12.next 10 (by decide) (by decide) link12
lemma span13 : Covers 262 282 := by
  have h := st13.cells 10 (by decide) (by decide) (by decide) run13
  norm_num at h
  exact h

lemma st14 : At 283 a14 b14 c14 d14 := st13.next 10 (by decide) (by decide) link13
lemma span14 : Covers 282 302 := by
  have h := st14.cells 10 (by decide) (by decide) (by decide) run14
  norm_num at h
  exact h

lemma st15 : At 303 a15 b15 c15 d15 := st14.next 10 (by decide) (by decide) link14
lemma span15 : Covers 302 322 := by
  have h := st15.cells 10 (by decide) (by decide) (by decide) run15
  norm_num at h
  exact h

lemma st16 : At 323 a16 b16 c16 d16 := st15.next 10 (by decide) (by decide) link15
lemma span16 : Covers 322 342 := by
  have h := st16.cells 10 (by decide) (by decide) (by decide) run16
  norm_num at h
  exact h

lemma st17 : At 343 a17 b17 c17 d17 := st16.next 10 (by decide) (by decide) link16
lemma span17 : Covers 342 362 := by
  have h := st17.cells 10 (by decide) (by decide) (by decide) run17
  norm_num at h
  exact h

lemma st18 : At 363 a18 b18 c18 d18 := st17.next 10 (by decide) (by decide) link17
lemma span18 : Covers 362 382 := by
  have h := st18.cells 10 (by decide) (by decide) (by decide) run18
  norm_num at h
  exact h

lemma st19 : At 383 a19 b19 c19 d19 := st18.next 10 (by decide) (by decide) link18
lemma span19 : Covers 382 402 := by
  have h := st19.cells 10 (by decide) (by decide) (by decide) run19
  norm_num at h
  exact h

lemma group1 : Covers 202 402 := (Covers.join (Covers.join (Covers.join span10 span11) (Covers.join span12 (Covers.join span13 span14))) (Covers.join (Covers.join span15 span16) (Covers.join span17 (Covers.join span18 span19))))

end Ramp.Cert

namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

lemma st20 : At 403 a20 b20 c20 d20 := st19.next 10 (by decide) (by decide) link19
lemma span20 : Covers 402 422 := by
  have h := st20.cells 10 (by decide) (by decide) (by decide) run20
  norm_num at h
  exact h

lemma st21 : At 423 a21 b21 c21 d21 := st20.next 10 (by decide) (by decide) link20
lemma span21 : Covers 422 442 := by
  have h := st21.cells 10 (by decide) (by decide) (by decide) run21
  norm_num at h
  exact h

lemma st22 : At 443 a22 b22 c22 d22 := st21.next 10 (by decide) (by decide) link21
lemma span22 : Covers 442 462 := by
  have h := st22.cells 10 (by decide) (by decide) (by decide) run22
  norm_num at h
  exact h

lemma st23 : At 463 a23 b23 c23 d23 := st22.next 10 (by decide) (by decide) link22
lemma span23 : Covers 462 482 := by
  have h := st23.cells 10 (by decide) (by decide) (by decide) run23
  norm_num at h
  exact h

lemma st24 : At 483 a24 b24 c24 d24 := st23.next 10 (by decide) (by decide) link23
lemma span24 : Covers 482 502 := by
  have h := st24.cells 10 (by decide) (by decide) (by decide) run24
  norm_num at h
  exact h

lemma st25 : At 503 a25 b25 c25 d25 := st24.next 10 (by decide) (by decide) link24
lemma span25 : Covers 502 522 := by
  have h := st25.cells 10 (by decide) (by decide) (by decide) run25
  norm_num at h
  exact h

lemma st26 : At 523 a26 b26 c26 d26 := st25.next 10 (by decide) (by decide) link25
lemma span26 : Covers 522 542 := by
  have h := st26.cells 10 (by decide) (by decide) (by decide) run26
  norm_num at h
  exact h

lemma st27 : At 543 a27 b27 c27 d27 := st26.next 10 (by decide) (by decide) link26
lemma span27 : Covers 542 562 := by
  have h := st27.cells 10 (by decide) (by decide) (by decide) run27
  norm_num at h
  exact h

lemma st28 : At 563 a28 b28 c28 d28 := st27.next 10 (by decide) (by decide) link27
lemma span28 : Covers 562 582 := by
  have h := st28.cells 10 (by decide) (by decide) (by decide) run28
  norm_num at h
  exact h

lemma st29 : At 583 a29 b29 c29 d29 := st28.next 10 (by decide) (by decide) link28
lemma span29 : Covers 582 602 := by
  have h := st29.cells 10 (by decide) (by decide) (by decide) run29
  norm_num at h
  exact h

lemma group2 : Covers 402 602 := (Covers.join (Covers.join (Covers.join span20 span21) (Covers.join span22 (Covers.join span23 span24))) (Covers.join (Covers.join span25 span26) (Covers.join span27 (Covers.join span28 span29))))

end Ramp.Cert

namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

lemma st30 : At 603 a30 b30 c30 d30 := st29.next 10 (by decide) (by decide) link29
lemma span30 : Covers 602 622 := by
  have h := st30.cells 10 (by decide) (by decide) (by decide) run30
  norm_num at h
  exact h

lemma st31 : At 623 a31 b31 c31 d31 := st30.next 10 (by decide) (by decide) link30
lemma span31 : Covers 622 642 := by
  have h := st31.cells 10 (by decide) (by decide) (by decide) run31
  norm_num at h
  exact h

lemma st32 : At 643 a32 b32 c32 d32 := st31.next 10 (by decide) (by decide) link31
lemma span32 : Covers 642 662 := by
  have h := st32.cells 10 (by decide) (by decide) (by decide) run32
  norm_num at h
  exact h

lemma st33 : At 663 a33 b33 c33 d33 := st32.next 10 (by decide) (by decide) link32
lemma span33 : Covers 662 682 := by
  have h := st33.cells 10 (by decide) (by decide) (by decide) run33
  norm_num at h
  exact h

lemma st34 : At 683 a34 b34 c34 d34 := st33.next 10 (by decide) (by decide) link33
lemma span34 : Covers 682 702 := by
  have h := st34.cells 10 (by decide) (by decide) (by decide) run34
  norm_num at h
  exact h

lemma st35 : At 703 a35 b35 c35 d35 := st34.next 10 (by decide) (by decide) link34
lemma span35 : Covers 702 722 := by
  have h := st35.cells 10 (by decide) (by decide) (by decide) run35
  norm_num at h
  exact h

lemma st36 : At 723 a36 b36 c36 d36 := st35.next 10 (by decide) (by decide) link35
lemma span36 : Covers 722 742 := by
  have h := st36.cells 10 (by decide) (by decide) (by decide) run36
  norm_num at h
  exact h

lemma st37 : At 743 a37 b37 c37 d37 := st36.next 10 (by decide) (by decide) link36
lemma span37 : Covers 742 762 := by
  have h := st37.cells 10 (by decide) (by decide) (by decide) run37
  norm_num at h
  exact h

lemma st38 : At 763 a38 b38 c38 d38 := st37.next 10 (by decide) (by decide) link37
lemma span38 : Covers 762 782 := by
  have h := st38.cells 10 (by decide) (by decide) (by decide) run38
  norm_num at h
  exact h

lemma st39 : At 783 a39 b39 c39 d39 := st38.next 10 (by decide) (by decide) link38
lemma span39 : Covers 782 802 := by
  have h := st39.cells 10 (by decide) (by decide) (by decide) run39
  norm_num at h
  exact h

lemma group3 : Covers 602 802 := (Covers.join (Covers.join (Covers.join span30 span31) (Covers.join span32 (Covers.join span33 span34))) (Covers.join (Covers.join span35 span36) (Covers.join span37 (Covers.join span38 span39))))

end Ramp.Cert
