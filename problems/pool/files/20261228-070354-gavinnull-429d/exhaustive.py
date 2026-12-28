import numpy as np
U8=np.arange(256,dtype=np.int64); U16=np.arange(65536,dtype=np.int64)
# series: u8+u8 computed in u16 must equal Nat r1+r2
s_nat=U8[:,None]+U8[None,:]
s_u16=(U8[:,None].astype(np.uint16)+U8[None,:].astype(np.uint16)).astype(np.int64)
print("series max", s_nat.max(), "<=65535:", s_nat.max()<=65535, "u16==Nat:", bool((s_u16==s_nat).all()))
# voltage: u8*u16 computed in u32 equals Nat i*r for all inputs
v_nat=U8[:,None]*U16[None,:]
v_u32=(U8[:,None].astype(np.uint32)*U16[None,:].astype(np.uint32)).astype(np.int64)
print("voltage max", v_nat.max(), "255*65535=",255*65535, "<2^32:", v_nat.max()<2**32, "u32==Nat:", bool((v_u32==v_nat).all()))
# product_bound: i<=255, r<=65535 -> i*r <= 255*65535 (exhaustive on domain)
print("product_bound holds on full u8 x u16:", bool((v_nat<=255*65535).all()))
# circuit: voltage(i, series(r1,r2)) in machine arithmetic == i*(r1+r2) Nat; split_voltage
ok=True; ok2=True
for i in range(256):
    m=(np.uint32(i)*s_u16.astype(np.uint16).astype(np.uint32)).astype(np.int64)
    nat=i*s_nat
    ok &= bool((m==nat).all()); ok2 &= bool((nat==i*U8[:,None]+i*U8[None,:]).all())
print("circuit machine==i*(r1+r2) for all 256^3:", ok, " split_voltage:", ok2)
print("circuit max", 255*510)
# negative control: a narrower result type would overflow
print("u16 would overflow for voltage:", v_nat.max()>65535, "; i*(r1+r2) max", 255*510, "> 65535:", 255*510>65535)
