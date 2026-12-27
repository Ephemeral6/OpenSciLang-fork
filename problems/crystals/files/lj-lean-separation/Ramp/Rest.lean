import Ramp.Half
import Ramp.Part40
import Ramp.Part41
import Ramp.Part42
import Ramp.Part43
import Ramp.Part44
import Ramp.Part45
import Ramp.Part46
import Ramp.Part47
import Ramp.Part48
import Ramp.Part49
import Ramp.Part50
import Ramp.Part51
import Ramp.Part52
import Ramp.Part53
import Ramp.Part54
import Ramp.Part55
import Ramp.Part56
import Ramp.Part57
import Ramp.Part58
import Ramp.Part59
import Ramp.Part60
import Ramp.Part61
import Ramp.Part62
import Ramp.Part63
import Ramp.Part64
import Ramp.Part65
import Ramp.Part66
import Ramp.Part67
import Ramp.Part68
import Ramp.Part69
import Ramp.Part70
import Ramp.Part71
import Ramp.Part72
import Ramp.Part73
import Ramp.Part74
import Ramp.Part75
import Ramp.Part76
import Ramp.Part77
import Ramp.Part78
import Ramp.Part79
import Ramp.Part80
import Ramp.Part81
import Ramp.Part82
import Ramp.Part83
import Ramp.Part84
import Ramp.Part85
import Ramp.Part86
import Ramp.Part87
import Ramp.Part88
import Ramp.Part89
import Ramp.Part90
import Ramp.Part91
import Ramp.Part92
import Ramp.Part93
import Ramp.Part94

namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

lemma st40 : At 803 a40 b40 c40 d40 := st39.next 10 (by decide) (by decide) link39
lemma span40 : Covers 802 822 := by
  have h := st40.cells 10 (by decide) (by decide) (by decide) run40
  norm_num at h
  exact h

lemma st41 : At 823 a41 b41 c41 d41 := st40.next 10 (by decide) (by decide) link40
lemma span41 : Covers 822 842 := by
  have h := st41.cells 10 (by decide) (by decide) (by decide) run41
  norm_num at h
  exact h

lemma st42 : At 843 a42 b42 c42 d42 := st41.next 10 (by decide) (by decide) link41
lemma span42 : Covers 842 862 := by
  have h := st42.cells 10 (by decide) (by decide) (by decide) run42
  norm_num at h
  exact h

lemma st43 : At 863 a43 b43 c43 d43 := st42.next 10 (by decide) (by decide) link42
lemma span43 : Covers 862 882 := by
  have h := st43.cells 10 (by decide) (by decide) (by decide) run43
  norm_num at h
  exact h

lemma st44 : At 883 a44 b44 c44 d44 := st43.next 10 (by decide) (by decide) link43
lemma span44 : Covers 882 902 := by
  have h := st44.cells 10 (by decide) (by decide) (by decide) run44
  norm_num at h
  exact h

lemma st45 : At 903 a45 b45 c45 d45 := st44.next 10 (by decide) (by decide) link44
lemma span45 : Covers 902 922 := by
  have h := st45.cells 10 (by decide) (by decide) (by decide) run45
  norm_num at h
  exact h

lemma st46 : At 923 a46 b46 c46 d46 := st45.next 10 (by decide) (by decide) link45
lemma span46 : Covers 922 942 := by
  have h := st46.cells 10 (by decide) (by decide) (by decide) run46
  norm_num at h
  exact h

lemma st47 : At 943 a47 b47 c47 d47 := st46.next 10 (by decide) (by decide) link46
lemma span47 : Covers 942 962 := by
  have h := st47.cells 10 (by decide) (by decide) (by decide) run47
  norm_num at h
  exact h

lemma st48 : At 963 a48 b48 c48 d48 := st47.next 10 (by decide) (by decide) link47
lemma span48 : Covers 962 982 := by
  have h := st48.cells 10 (by decide) (by decide) (by decide) run48
  norm_num at h
  exact h

lemma st49 : At 983 a49 b49 c49 d49 := st48.next 10 (by decide) (by decide) link48
lemma span49 : Covers 982 1002 := by
  have h := st49.cells 10 (by decide) (by decide) (by decide) run49
  norm_num at h
  exact h

lemma group4 : Covers 802 1002 := (Covers.join (Covers.join (Covers.join span40 span41) (Covers.join span42 (Covers.join span43 span44))) (Covers.join (Covers.join span45 span46) (Covers.join span47 (Covers.join span48 span49))))

end Ramp.Cert

namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

lemma st50 : At 1003 a50 b50 c50 d50 := st49.next 10 (by decide) (by decide) link49
lemma span50 : Covers 1002 1022 := by
  have h := st50.cells 10 (by decide) (by decide) (by decide) run50
  norm_num at h
  exact h

lemma st51 : At 1023 a51 b51 c51 d51 := st50.next 10 (by decide) (by decide) link50
lemma span51 : Covers 1022 1042 := by
  have h := st51.cells 10 (by decide) (by decide) (by decide) run51
  norm_num at h
  exact h

lemma st52 : At 1043 a52 b52 c52 d52 := st51.next 10 (by decide) (by decide) link51
lemma span52 : Covers 1042 1062 := by
  have h := st52.cells 10 (by decide) (by decide) (by decide) run52
  norm_num at h
  exact h

lemma st53 : At 1063 a53 b53 c53 d53 := st52.next 10 (by decide) (by decide) link52
lemma span53 : Covers 1062 1082 := by
  have h := st53.cells 10 (by decide) (by decide) (by decide) run53
  norm_num at h
  exact h

lemma st54 : At 1083 a54 b54 c54 d54 := st53.next 10 (by decide) (by decide) link53
lemma span54 : Covers 1082 1102 := by
  have h := st54.cells 10 (by decide) (by decide) (by decide) run54
  norm_num at h
  exact h

lemma st55 : At 1103 a55 b55 c55 d55 := st54.next 10 (by decide) (by decide) link54
lemma span55 : Covers 1102 1122 := by
  have h := st55.cells 10 (by decide) (by decide) (by decide) run55
  norm_num at h
  exact h

lemma st56 : At 1123 a56 b56 c56 d56 := st55.next 10 (by decide) (by decide) link55
lemma span56 : Covers 1122 1142 := by
  have h := st56.cells 10 (by decide) (by decide) (by decide) run56
  norm_num at h
  exact h

lemma st57 : At 1143 a57 b57 c57 d57 := st56.next 10 (by decide) (by decide) link56
lemma span57 : Covers 1142 1162 := by
  have h := st57.cells 10 (by decide) (by decide) (by decide) run57
  norm_num at h
  exact h

lemma st58 : At 1163 a58 b58 c58 d58 := st57.next 10 (by decide) (by decide) link57
lemma span58 : Covers 1162 1182 := by
  have h := st58.cells 10 (by decide) (by decide) (by decide) run58
  norm_num at h
  exact h

lemma st59 : At 1183 a59 b59 c59 d59 := st58.next 10 (by decide) (by decide) link58
lemma span59 : Covers 1182 1202 := by
  have h := st59.cells 10 (by decide) (by decide) (by decide) run59
  norm_num at h
  exact h

lemma group5 : Covers 1002 1202 := (Covers.join (Covers.join (Covers.join span50 span51) (Covers.join span52 (Covers.join span53 span54))) (Covers.join (Covers.join span55 span56) (Covers.join span57 (Covers.join span58 span59))))

end Ramp.Cert

namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

lemma st60 : At 1203 a60 b60 c60 d60 := st59.next 10 (by decide) (by decide) link59
lemma span60 : Covers 1202 1222 := by
  have h := st60.cells 10 (by decide) (by decide) (by decide) run60
  norm_num at h
  exact h

lemma st61 : At 1223 a61 b61 c61 d61 := st60.next 10 (by decide) (by decide) link60
lemma span61 : Covers 1222 1242 := by
  have h := st61.cells 10 (by decide) (by decide) (by decide) run61
  norm_num at h
  exact h

lemma st62 : At 1243 a62 b62 c62 d62 := st61.next 10 (by decide) (by decide) link61
lemma span62 : Covers 1242 1262 := by
  have h := st62.cells 10 (by decide) (by decide) (by decide) run62
  norm_num at h
  exact h

lemma st63 : At 1263 a63 b63 c63 d63 := st62.next 10 (by decide) (by decide) link62
lemma span63 : Covers 1262 1282 := by
  have h := st63.cells 10 (by decide) (by decide) (by decide) run63
  norm_num at h
  exact h

lemma st64 : At 1283 a64 b64 c64 d64 := st63.next 10 (by decide) (by decide) link63
lemma span64 : Covers 1282 1302 := by
  have h := st64.cells 10 (by decide) (by decide) (by decide) run64
  norm_num at h
  exact h

lemma st65 : At 1303 a65 b65 c65 d65 := st64.next 10 (by decide) (by decide) link64
lemma span65 : Covers 1302 1322 := by
  have h := st65.cells 10 (by decide) (by decide) (by decide) run65
  norm_num at h
  exact h

lemma st66 : At 1323 a66 b66 c66 d66 := st65.next 10 (by decide) (by decide) link65
lemma span66 : Covers 1322 1342 := by
  have h := st66.cells 10 (by decide) (by decide) (by decide) run66
  norm_num at h
  exact h

lemma st67 : At 1343 a67 b67 c67 d67 := st66.next 10 (by decide) (by decide) link66
lemma span67 : Covers 1342 1362 := by
  have h := st67.cells 10 (by decide) (by decide) (by decide) run67
  norm_num at h
  exact h

lemma st68 : At 1363 a68 b68 c68 d68 := st67.next 10 (by decide) (by decide) link67
lemma span68 : Covers 1362 1382 := by
  have h := st68.cells 10 (by decide) (by decide) (by decide) run68
  norm_num at h
  exact h

lemma st69 : At 1383 a69 b69 c69 d69 := st68.next 10 (by decide) (by decide) link68
lemma span69 : Covers 1382 1402 := by
  have h := st69.cells 10 (by decide) (by decide) (by decide) run69
  norm_num at h
  exact h

lemma group6 : Covers 1202 1402 := (Covers.join (Covers.join (Covers.join span60 span61) (Covers.join span62 (Covers.join span63 span64))) (Covers.join (Covers.join span65 span66) (Covers.join span67 (Covers.join span68 span69))))

end Ramp.Cert

namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

lemma st70 : At 1403 a70 b70 c70 d70 := st69.next 10 (by decide) (by decide) link69
lemma span70 : Covers 1402 1422 := by
  have h := st70.cells 10 (by decide) (by decide) (by decide) run70
  norm_num at h
  exact h

lemma st71 : At 1423 a71 b71 c71 d71 := st70.next 10 (by decide) (by decide) link70
lemma span71 : Covers 1422 1442 := by
  have h := st71.cells 10 (by decide) (by decide) (by decide) run71
  norm_num at h
  exact h

lemma st72 : At 1443 a72 b72 c72 d72 := st71.next 10 (by decide) (by decide) link71
lemma span72 : Covers 1442 1462 := by
  have h := st72.cells 10 (by decide) (by decide) (by decide) run72
  norm_num at h
  exact h

lemma st73 : At 1463 a73 b73 c73 d73 := st72.next 10 (by decide) (by decide) link72
lemma span73 : Covers 1462 1482 := by
  have h := st73.cells 10 (by decide) (by decide) (by decide) run73
  norm_num at h
  exact h

lemma st74 : At 1483 a74 b74 c74 d74 := st73.next 10 (by decide) (by decide) link73
lemma span74 : Covers 1482 1502 := by
  have h := st74.cells 10 (by decide) (by decide) (by decide) run74
  norm_num at h
  exact h

lemma st75 : At 1503 a75 b75 c75 d75 := st74.next 10 (by decide) (by decide) link74
lemma span75 : Covers 1502 1522 := by
  have h := st75.cells 10 (by decide) (by decide) (by decide) run75
  norm_num at h
  exact h

lemma st76 : At 1523 a76 b76 c76 d76 := st75.next 10 (by decide) (by decide) link75
lemma span76 : Covers 1522 1542 := by
  have h := st76.cells 10 (by decide) (by decide) (by decide) run76
  norm_num at h
  exact h

lemma st77 : At 1543 a77 b77 c77 d77 := st76.next 10 (by decide) (by decide) link76
lemma span77 : Covers 1542 1562 := by
  have h := st77.cells 10 (by decide) (by decide) (by decide) run77
  norm_num at h
  exact h

lemma st78 : At 1563 a78 b78 c78 d78 := st77.next 10 (by decide) (by decide) link77
lemma span78 : Covers 1562 1582 := by
  have h := st78.cells 10 (by decide) (by decide) (by decide) run78
  norm_num at h
  exact h

lemma st79 : At 1583 a79 b79 c79 d79 := st78.next 10 (by decide) (by decide) link78
lemma span79 : Covers 1582 1602 := by
  have h := st79.cells 10 (by decide) (by decide) (by decide) run79
  norm_num at h
  exact h

lemma group7 : Covers 1402 1602 := (Covers.join (Covers.join (Covers.join span70 span71) (Covers.join span72 (Covers.join span73 span74))) (Covers.join (Covers.join span75 span76) (Covers.join span77 (Covers.join span78 span79))))

end Ramp.Cert

namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

lemma st80 : At 1603 a80 b80 c80 d80 := st79.next 10 (by decide) (by decide) link79
lemma span80 : Covers 1602 1622 := by
  have h := st80.cells 10 (by decide) (by decide) (by decide) run80
  norm_num at h
  exact h

lemma st81 : At 1623 a81 b81 c81 d81 := st80.next 10 (by decide) (by decide) link80
lemma span81 : Covers 1622 1642 := by
  have h := st81.cells 10 (by decide) (by decide) (by decide) run81
  norm_num at h
  exact h

lemma st82 : At 1643 a82 b82 c82 d82 := st81.next 10 (by decide) (by decide) link81
lemma span82 : Covers 1642 1662 := by
  have h := st82.cells 10 (by decide) (by decide) (by decide) run82
  norm_num at h
  exact h

lemma st83 : At 1663 a83 b83 c83 d83 := st82.next 10 (by decide) (by decide) link82
lemma span83 : Covers 1662 1682 := by
  have h := st83.cells 10 (by decide) (by decide) (by decide) run83
  norm_num at h
  exact h

lemma st84 : At 1683 a84 b84 c84 d84 := st83.next 10 (by decide) (by decide) link83
lemma span84 : Covers 1682 1702 := by
  have h := st84.cells 10 (by decide) (by decide) (by decide) run84
  norm_num at h
  exact h

lemma st85 : At 1703 a85 b85 c85 d85 := st84.next 10 (by decide) (by decide) link84
lemma span85 : Covers 1702 1722 := by
  have h := st85.cells 10 (by decide) (by decide) (by decide) run85
  norm_num at h
  exact h

lemma st86 : At 1723 a86 b86 c86 d86 := st85.next 10 (by decide) (by decide) link85
lemma span86 : Covers 1722 1742 := by
  have h := st86.cells 10 (by decide) (by decide) (by decide) run86
  norm_num at h
  exact h

lemma st87 : At 1743 a87 b87 c87 d87 := st86.next 10 (by decide) (by decide) link86
lemma span87 : Covers 1742 1762 := by
  have h := st87.cells 10 (by decide) (by decide) (by decide) run87
  norm_num at h
  exact h

lemma st88 : At 1763 a88 b88 c88 d88 := st87.next 10 (by decide) (by decide) link87
lemma span88 : Covers 1762 1782 := by
  have h := st88.cells 10 (by decide) (by decide) (by decide) run88
  norm_num at h
  exact h

lemma st89 : At 1783 a89 b89 c89 d89 := st88.next 10 (by decide) (by decide) link88
lemma span89 : Covers 1782 1802 := by
  have h := st89.cells 10 (by decide) (by decide) (by decide) run89
  norm_num at h
  exact h

lemma group8 : Covers 1602 1802 := (Covers.join (Covers.join (Covers.join span80 span81) (Covers.join span82 (Covers.join span83 span84))) (Covers.join (Covers.join span85 span86) (Covers.join span87 (Covers.join span88 span89))))

end Ramp.Cert

namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

lemma st90 : At 1803 a90 b90 c90 d90 := st89.next 10 (by decide) (by decide) link89
lemma span90 : Covers 1802 1822 := by
  have h := st90.cells 10 (by decide) (by decide) (by decide) run90
  norm_num at h
  exact h

lemma st91 : At 1823 a91 b91 c91 d91 := st90.next 10 (by decide) (by decide) link90
lemma span91 : Covers 1822 1842 := by
  have h := st91.cells 10 (by decide) (by decide) (by decide) run91
  norm_num at h
  exact h

lemma st92 : At 1843 a92 b92 c92 d92 := st91.next 10 (by decide) (by decide) link91
lemma span92 : Covers 1842 1862 := by
  have h := st92.cells 10 (by decide) (by decide) (by decide) run92
  norm_num at h
  exact h

lemma st93 : At 1863 a93 b93 c93 d93 := st92.next 10 (by decide) (by decide) link92
lemma span93 : Covers 1862 1882 := by
  have h := st93.cells 10 (by decide) (by decide) (by decide) run93
  norm_num at h
  exact h

lemma st94 : At 1883 a94 b94 c94 d94 := st93.next 10 (by decide) (by decide) link93
lemma span94 : Covers 1882 1902 := by
  have h := st94.cells 10 (by decide) (by decide) (by decide) run94
  norm_num at h
  exact h

lemma group9 : Covers 1802 1902 := (Covers.join (Covers.join span90 span91) (Covers.join span92 (Covers.join span93 span94)))

end Ramp.Cert
