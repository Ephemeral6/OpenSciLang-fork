import SpatialProofs
import Quartics
namespace WC
open LJ
set_option maxRecDepth 100000

/-- Residual positivity on the entire ray starting at the physical squared distance L/C. -/
def RayOK (L C : ℤ) : Prop := ∀ y : ℝ, (L:ℝ) / C ≤ 4*y →
    0 ≤ ev s96 y + 2 * Gsum rows96 (4*y) * ev t96 y

theorem stepRay {L C H D : ℤ} {pt q : P4} {K : ℕ} {cuts : List (ℤ × ℤ)}
    (ep : spacePoint pt L C = true)
    (hp : quarticPoint rows96 pt L C = true)
    (es : spaceCheck q L C H D K cuts = true)
    (hs : quarticCheck rows96 q L C H D = true)
    (tail : RayOK H D) : RayOK L C := by
  intro y hy
  rcases hy.eq_or_lt with he|hl
  · rw [← quartic_point_sound hp he.symm]
    exact space_point_sound ep he.symm
  rcases lt_or_ge (4*y) ((H:ℝ)/D) with hh|hh
  · rw [← quartic_sound hs hl hh]
    exact space_sound es hl.le hh.le
  exact tail y hh

theorem endRay {L C : ℤ} {pt q : P4} {K : ℕ} {cuts : List (ℤ × ℤ)}
    (ep : spacePoint pt L C = true)
    (hp : quarticPoint rows96 pt L C = true)
    (es : spaceTail q L C K cuts = true)
    (hs : quarticTail rows96 q L C = true) : RayOK L C := by
  intro y hy
  rcases hy.eq_or_lt with he|hl
  · rw [← quartic_point_sound hp he.symm]
    exact space_point_sound ep he.symm
  rw [← quartic_tail_sound hs hl]
  exact space_tail_sound es hl.le

theorem atPoint60 : quarticPoint rows96 pt60 1142402194881 500000000000 = true := by decide +kernel
theorem onPiece60 : quarticTail rows96 q60 1142402194881 500000000000 = true := by decide +kernel
theorem ray60 : RayOK 1142402194881 500000000000 :=
  endRay endpoint60 atPoint60 positive60 onPiece60

theorem atPoint59 : quarticPoint rows96 pt59 45516535561 20000000000 = true := by decide +kernel
theorem onPiece59 : quarticCheck rows96 q59 45516535561 20000000000 1142402194881 500000000000 = true := by decide +kernel
theorem ray59 : RayOK 45516535561 20000000000 :=
  stepRay endpoint59 atPoint59 positive59 onPiece59 ray60

theorem atPoint58 : quarticPoint rows96 pt58 9 4 = true := by decide +kernel
theorem onPiece58 : quarticCheck rows96 q58 9 4 45516535561 20000000000 = true := by decide +kernel
theorem ray58 : RayOK 9 4 :=
  stepRay endpoint58 atPoint58 positive58 onPiece58 ray59

theorem atPoint57 : quarticPoint rows96 pt57 43740452929 20000000000 = true := by decide +kernel
theorem onPiece57 : quarticCheck rows96 q57 43740452929 20000000000 9 4 = true := by decide +kernel
theorem ray57 : RayOK 43740452929 20000000000 :=
  stepRay endpoint57 atPoint57 positive57 onPiece57 ray58

theorem atPoint56 : quarticPoint rows96 pt56 272828603761 125000000000 = true := by decide +kernel
theorem onPiece56 : quarticCheck rows96 q56 272828603761 125000000000 43740452929 20000000000 = true := by decide +kernel
theorem ray56 : RayOK 272828603761 125000000000 :=
  stepRay endpoint56 atPoint56 positive56 onPiece56 ray57

theorem atPoint55 : quarticPoint rows96 pt55 1061452369 488281250 = true := by decide +kernel
theorem onPiece55 : quarticCheck rows96 q55 1061452369 488281250 272828603761 125000000000 = true := by decide +kernel
theorem ray55 : RayOK 1061452369 488281250 :=
  stepRay endpoint55 atPoint55 positive55 onPiece55 ray56

theorem atPoint54 : quarticPoint rows96 pt54 10825488729 5000000000 = true := by decide +kernel
theorem onPiece54 : quarticCheck rows96 q54 10825488729 5000000000 1061452369 488281250 = true := by decide +kernel
theorem ray54 : RayOK 10825488729 5000000000 :=
  stepRay endpoint54 atPoint54 positive54 onPiece54 ray55

theorem atPoint53 : quarticPoint rows96 pt53 67386209761 31250000000 = true := by decide +kernel
theorem onPiece53 : quarticCheck rows96 q53 67386209761 31250000000 10825488729 5000000000 = true := by decide +kernel
theorem ray53 : RayOK 67386209761 31250000000 :=
  stepRay endpoint53 atPoint53 positive53 onPiece53 ray54

theorem atPoint52 : quarticPoint rows96 pt52 1679988609 800000000 = true := by decide +kernel
theorem onPiece52 : quarticCheck rows96 q52 1679988609 800000000 67386209761 31250000000 = true := by decide +kernel
theorem ray52 : RayOK 1679988609 800000000 :=
  stepRay endpoint52 atPoint52 positive52 onPiece52 ray53

theorem atPoint51 : quarticPoint rows96 pt51 261960038401 125000000000 = true := by decide +kernel
theorem onPiece51 : quarticCheck rows96 q51 261960038401 125000000000 1679988609 800000000 = true := by decide +kernel
theorem ray51 : RayOK 261960038401 125000000000 :=
  stepRay endpoint51 atPoint51 positive51 onPiece51 ray52

theorem atPoint50 : quarticPoint rows96 pt50 1045689635641 500000000000 = true := by decide +kernel
theorem onPiece50 : quarticCheck rows96 q50 1045689635641 500000000000 261960038401 125000000000 = true := by decide +kernel
theorem ray50 : RayOK 1045689635641 500000000000 :=
  stepRay endpoint50 atPoint50 positive50 onPiece50 ray51

theorem atPoint49 : quarticPoint rows96 pt49 1296 625 = true := by decide +kernel
theorem onPiece49 : quarticCheck rows96 q49 1296 625 1045689635641 500000000000 = true := by decide +kernel
theorem ray49 : RayOK 1296 625 :=
  stepRay endpoint49 atPoint49 positive49 onPiece49 ray50

theorem atPoint48 : quarticPoint rows96 pt48 5041 2500 = true := by decide +kernel
theorem onPiece48 : quarticCheck rows96 q48 5041 2500 1296 625 = true := by decide +kernel
theorem ray48 : RayOK 5041 2500 :=
  stepRay endpoint48 atPoint48 positive48 onPiece48 ray49

theorem atPoint47 : quarticPoint rows96 pt47 121 64 = true := by decide +kernel
theorem onPiece47 : quarticCheck rows96 q47 121 64 5041 2500 = true := by decide +kernel
theorem ray47 : RayOK 121 64 :=
  stepRay endpoint47 atPoint47 positive47 onPiece47 ray48

theorem atPoint46 : quarticPoint rows96 pt46 729 400 = true := by decide +kernel
theorem onPiece46 : quarticCheck rows96 q46 729 400 121 64 = true := by decide +kernel
theorem ray46 : RayOK 729 400 :=
  stepRay endpoint46 atPoint46 positive46 onPiece46 ray47

theorem atPoint45 : quarticPoint rows96 pt45 11449 10000 = true := by decide +kernel
theorem onPiece45 : quarticCheck rows96 q45 11449 10000 729 400 = true := by decide +kernel
theorem ray45 : RayOK 11449 10000 :=
  stepRay endpoint45 atPoint45 positive45 onPiece45 ray46

theorem atPoint44 : quarticPoint rows96 pt44 830479689 800000000 = true := by decide +kernel
theorem onPiece44 : quarticCheck rows96 q44 830479689 800000000 11449 10000 = true := by decide +kernel
theorem ray44 : RayOK 830479689 800000000 :=
  stepRay endpoint44 atPoint44 positive44 onPiece44 ray45

theorem atPoint43 : quarticPoint rows96 pt43 129496408521 125000000000 = true := by decide +kernel
theorem onPiece43 : quarticCheck rows96 q43 129496408521 125000000000 830479689 800000000 = true := by decide +kernel
theorem ray43 : RayOK 129496408521 125000000000 :=
  stepRay endpoint43 atPoint43 positive43 onPiece43 ray44

theorem atPoint42 : quarticPoint rows96 pt42 1034289 1000000 = true := by decide +kernel
theorem onPiece42 : quarticCheck rows96 q42 1034289 1000000 129496408521 125000000000 = true := by decide +kernel
theorem ray42 : RayOK 1034289 1000000 :=
  stepRay endpoint42 atPoint42 positive42 onPiece42 ray43

theorem atPoint41 : quarticPoint rows96 pt41 516922554561 500000000000 = true := by decide +kernel
theorem onPiece41 : quarticCheck rows96 q41 516922554561 500000000000 1034289 1000000 = true := by decide +kernel
theorem ray41 : RayOK 516922554561 500000000000 :=
  stepRay endpoint41 atPoint41 positive41 onPiece41 ray42

theorem atPoint40 : quarticPoint rows96 pt40 41209 40000 = true := by decide +kernel
theorem onPiece40 : quarticCheck rows96 q40 41209 40000 516922554561 500000000000 = true := by decide +kernel
theorem ray40 : RayOK 41209 40000 :=
  stepRay endpoint40 atPoint40 positive40 onPiece40 ray41

theorem atPoint39 : quarticPoint rows96 pt39 1014049 1000000 = true := by decide +kernel
theorem onPiece39 : quarticCheck rows96 q39 1014049 1000000 41209 40000 = true := by decide +kernel
theorem ray39 : RayOK 1014049 1000000 :=
  stepRay endpoint39 atPoint39 positive39 onPiece39 ray40

theorem atPoint38 : quarticPoint rows96 pt38 504250777689 500000000000 = true := by decide +kernel
theorem onPiece38 : quarticCheck rows96 q38 504250777689 500000000000 1014049 1000000 = true := by decide +kernel
theorem ray38 : RayOK 504250777689 500000000000 :=
  stepRay endpoint38 atPoint38 positive38 onPiece38 ray39

theorem atPoint37 : quarticPoint rows96 pt37 9828162 9765625 = true := by decide +kernel
theorem onPiece37 : quarticCheck rows96 q37 9828162 9765625 504250777689 500000000000 = true := by decide +kernel
theorem ray37 : RayOK 9828162 9765625 :=
  stepRay endpoint37 atPoint37 positive37 onPiece37 ray38

theorem atPoint36 : quarticPoint rows96 pt36 125276850969 125000000000 = true := by decide +kernel
theorem onPiece36 : quarticCheck rows96 q36 125276850969 125000000000 9828162 9765625 = true := by decide +kernel
theorem ray36 : RayOK 125276850969 125000000000 :=
  stepRay endpoint36 atPoint36 positive36 onPiece36 ray37

theorem atPoint35 : quarticPoint rows96 pt35 31188580089 31250000000 = true := by decide +kernel
theorem onPiece35 : quarticCheck rows96 q35 31188580089 31250000000 125276850969 125000000000 = true := by decide +kernel
theorem ray35 : RayOK 31188580089 31250000000 :=
  stepRay endpoint35 atPoint35 positive35 onPiece35 ray36

theorem atPoint34 : quarticPoint rows96 pt34 124232881761 125000000000 = true := by decide +kernel
theorem onPiece34 : quarticCheck rows96 q34 124232881761 125000000000 31188580089 31250000000 = true := by decide +kernel
theorem ray34 : RayOK 124232881761 125000000000 :=
  stepRay endpoint34 atPoint34 positive34 onPiece34 ray35

theorem atPoint33 : quarticPoint rows96 pt33 39601 40000 = true := by decide +kernel
theorem onPiece33 : quarticCheck rows96 q33 39601 40000 124232881761 125000000000 = true := by decide +kernel
theorem ray33 : RayOK 39601 40000 :=
  stepRay endpoint33 atPoint33 positive33 onPiece33 ray34

theorem atPoint32 : quarticPoint rows96 pt32 247009 250000 = true := by decide +kernel
theorem onPiece32 : quarticCheck rows96 q32 247009 250000 39601 40000 = true := by decide +kernel
theorem ray32 : RayOK 247009 250000 :=
  stepRay endpoint32 atPoint32 positive32 onPiece32 ray33

theorem atPoint31 : quarticPoint rows96 pt31 15376 15625 = true := by decide +kernel
theorem onPiece31 : quarticCheck rows96 q31 15376 15625 247009 250000 = true := by decide +kernel
theorem ray31 : RayOK 15376 15625 :=
  stepRay endpoint31 atPoint31 positive31 onPiece31 ray32

theorem atPoint30 : quarticPoint rows96 pt30 9801 10000 = true := by decide +kernel
theorem onPiece30 : quarticCheck rows96 q30 9801 10000 15376 15625 = true := by decide +kernel
theorem ray30 : RayOK 9801 10000 :=
  stepRay endpoint30 atPoint30 positive30 onPiece30 ray31

theorem atPoint29 : quarticPoint rows96 pt29 61009 62500 = true := by decide +kernel
theorem onPiece29 : quarticCheck rows96 q29 61009 62500 9801 10000 = true := by decide +kernel
theorem ray29 : RayOK 61009 62500 :=
  stepRay endpoint29 atPoint29 positive29 onPiece29 ray30

theorem atPoint28 : quarticPoint rows96 pt28 1521 1600 = true := by decide +kernel
theorem onPiece28 : quarticCheck rows96 q28 1521 1600 61009 62500 = true := by decide +kernel
theorem ray28 : RayOK 1521 1600 :=
  stepRay endpoint28 atPoint28 positive28 onPiece28 ray29

theorem atPoint27 : quarticPoint rows96 pt27 237169 250000 = true := by decide +kernel
theorem onPiece27 : quarticCheck rows96 q27 237169 250000 1521 1600 = true := by decide +kernel
theorem ray27 : RayOK 237169 250000 :=
  stepRay endpoint27 atPoint27 positive27 onPiece27 ray28

theorem atPoint26 : quarticPoint rows96 pt26 946729 1000000 = true := by decide +kernel
theorem onPiece26 : quarticCheck rows96 q26 946729 1000000 237169 250000 = true := by decide +kernel
theorem ray26 : RayOK 946729 1000000 :=
  stepRay endpoint26 atPoint26 positive26 onPiece26 ray27

theorem atPoint25 : quarticPoint rows96 pt25 923521 1000000 = true := by decide +kernel
theorem onPiece25 : quarticCheck rows96 q25 923521 1000000 946729 1000000 = true := by decide +kernel
theorem ray25 : RayOK 923521 1000000 :=
  stepRay endpoint25 atPoint25 positive25 onPiece25 ray26

theorem atPoint24 : quarticPoint rows96 pt24 92205725263 100000000000 = true := by decide +kernel
theorem onPiece24 : quarticCheck rows96 q24 92205725263 100000000000 923521 1000000 = true := by decide +kernel
theorem ray24 : RayOK 92205725263 100000000000 :=
  stepRay endpoint24 atPoint24 positive24 onPiece24 ray25

theorem atPoint23 : quarticPoint rows96 pt23 576 625 = true := by decide +kernel
theorem onPiece23 : quarticCheck rows96 q23 576 625 92205725263 100000000000 = true := by decide +kernel
theorem ray23 : RayOK 576 625 :=
  stepRay endpoint23 atPoint23 positive23 onPiece23 ray24

theorem atPoint22 : quarticPoint rows96 pt22 18403218317 20000000000 = true := by decide +kernel
theorem onPiece22 : quarticCheck rows96 q22 18403218317 20000000000 576 625 = true := by decide +kernel
theorem ray22 : RayOK 18403218317 20000000000 :=
  stepRay endpoint22 atPoint22 positive22 onPiece22 ray23

theorem atPoint21 : quarticPoint rows96 pt21 45963876651 50000000000 = true := by decide +kernel
theorem onPiece21 : quarticCheck rows96 q21 45963876651 50000000000 18403218317 20000000000 = true := by decide +kernel
theorem ray21 : RayOK 45963876651 50000000000 :=
  stepRay endpoint21 atPoint21 positive21 onPiece21 ray22

theorem atPoint20 : quarticPoint rows96 pt20 229441 250000 = true := by decide +kernel
theorem onPiece20 : quarticCheck rows96 q20 229441 250000 45963876651 50000000000 = true := by decide +kernel
theorem ray20 : RayOK 229441 250000 :=
  stepRay endpoint20 atPoint20 positive20 onPiece20 ray21

theorem atPoint19 : quarticPoint rows96 pt19 45883561563 50000000000 = true := by decide +kernel
theorem onPiece19 : quarticCheck rows96 q19 45883561563 50000000000 229441 250000 = true := by decide +kernel
theorem ray19 : RayOK 45883561563 50000000000 :=
  stepRay endpoint19 atPoint19 positive19 onPiece19 ray20

theorem atPoint18 : quarticPoint rows96 pt18 1433619949 1562500000 = true := by decide +kernel
theorem onPiece18 : quarticCheck rows96 q18 1433619949 1562500000 45883561563 50000000000 = true := by decide +kernel
theorem ray18 : RayOK 1433619949 1562500000 :=
  stepRay endpoint18 atPoint18 positive18 onPiece18 ray19

theorem atPoint17 : quarticPoint rows96 pt17 114491352839 125000000000 = true := by decide +kernel
theorem onPiece17 : quarticCheck rows96 q17 114491352839 125000000000 1433619949 1562500000 = true := by decide +kernel
theorem ray17 : RayOK 114491352839 125000000000 :=
  stepRay endpoint17 atPoint17 positive17 onPiece17 ray18

theorem atPoint16 : quarticPoint rows96 pt16 57121 62500 = true := by decide +kernel
theorem onPiece16 : quarticCheck rows96 q16 57121 62500 114491352839 125000000000 = true := by decide +kernel
theorem ray16 : RayOK 57121 62500 :=
  stepRay endpoint16 atPoint16 positive16 onPiece16 ray17

theorem atPoint15 : quarticPoint rows96 pt15 227529 250000 = true := by decide +kernel
theorem onPiece15 : quarticCheck rows96 q15 227529 250000 57121 62500 = true := by decide +kernel
theorem ray15 : RayOK 227529 250000 :=
  stepRay endpoint15 atPoint15 positive15 onPiece15 ray16

theorem atPoint14 : quarticPoint rows96 pt14 18096263343 20000000000 = true := by decide +kernel
theorem onPiece14 : quarticCheck rows96 q14 18096263343 20000000000 227529 250000 = true := by decide +kernel
theorem ray14 : RayOK 18096263343 20000000000 :=
  stepRay endpoint14 atPoint14 positive14 onPiece14 ray15

theorem atPoint13 : quarticPoint rows96 pt13 225992990719 250000000000 = true := by decide +kernel
theorem onPiece13 : quarticCheck rows96 q13 225992990719 250000000000 18096263343 20000000000 = true := by decide +kernel
theorem ray13 : RayOK 225992990719 250000000000 :=
  stepRay endpoint13 atPoint13 positive13 onPiece13 ray14

theorem atPoint12 : quarticPoint rows96 pt12 451566379301 500000000000 = true := by decide +kernel
theorem onPiece12 : quarticCheck rows96 q12 451566379301 500000000000 225992990719 250000000000 = true := by decide +kernel
theorem ray12 : RayOK 451566379301 500000000000 :=
  stepRay endpoint12 atPoint12 positive12 onPiece12 ray13

theorem atPoint11 : quarticPoint rows96 pt11 3611493037 4000000000 = true := by decide +kernel
theorem onPiece11 : quarticCheck rows96 q11 3611493037 4000000000 451566379301 500000000000 = true := by decide +kernel
theorem ray11 : RayOK 3611493037 4000000000 :=
  stepRay endpoint11 atPoint11 positive11 onPiece11 ray12

theorem atPoint10 : quarticPoint rows96 pt10 45101493821 50000000000 = true := by decide +kernel
theorem onPiece10 : quarticCheck rows96 q10 45101493821 50000000000 3611493037 4000000000 = true := by decide +kernel
theorem ray10 : RayOK 45101493821 50000000000 :=
  stepRay endpoint10 atPoint10 positive10 onPiece10 ray11

theorem atPoint9 : quarticPoint rows96 pt9 18032750961 20000000000 = true := by decide +kernel
theorem onPiece9 : quarticCheck rows96 q9 18032750961 20000000000 45101493821 50000000000 = true := by decide +kernel
theorem ray9 : RayOK 18032750961 20000000000 :=
  stepRay endpoint9 atPoint9 positive9 onPiece9 ray10

theorem atPoint8 : quarticPoint rows96 pt8 112478265249 125000000000 = true := by decide +kernel
theorem onPiece8 : quarticCheck rows96 q8 112478265249 125000000000 18032750961 20000000000 = true := by decide +kernel
theorem ray8 : RayOK 112478265249 125000000000 :=
  stepRay endpoint8 atPoint8 positive8 onPiece8 ray9

theorem atPoint7 : quarticPoint rows96 pt7 437601921 488281250 = true := by decide +kernel
theorem onPiece7 : quarticCheck rows96 q7 437601921 488281250 112478265249 125000000000 = true := by decide +kernel
theorem ray7 : RayOK 437601921 488281250 :=
  stepRay endpoint7 atPoint7 positive7 onPiece7 ray8

theorem atPoint6 : quarticPoint rows96 pt6 4462993161 5000000000 = true := by decide +kernel
theorem onPiece6 : quarticCheck rows96 q6 4462993161 5000000000 437601921 488281250 = true := by decide +kernel
theorem ray6 : RayOK 4462993161 5000000000 :=
  stepRay endpoint6 atPoint6 positive6 onPiece6 ray7

theorem atPoint5 : quarticPoint rows96 pt5 27781119249 31250000000 = true := by decide +kernel
theorem onPiece5 : quarticCheck rows96 q5 27781119249 31250000000 4462993161 5000000000 = true := by decide +kernel
theorem ray5 : RayOK 27781119249 31250000000 :=
  stepRay endpoint5 atPoint5 positive5 onPiece5 ray6

theorem atPoint4 : quarticPoint rows96 pt4 692604081 800000000 = true := by decide +kernel
theorem onPiece4 : quarticCheck rows96 q4 692604081 800000000 27781119249 31250000000 = true := by decide +kernel
theorem ray4 : RayOK 692604081 800000000 :=
  stepRay endpoint4 atPoint4 positive4 onPiece4 ray5

theorem atPoint3 : quarticPoint rows96 pt3 107997513009 125000000000 = true := by decide +kernel
theorem onPiece3 : quarticCheck rows96 q3 107997513009 125000000000 692604081 800000000 = true := by decide +kernel
theorem ray3 : RayOK 107997513009 125000000000 :=
  stepRay endpoint3 atPoint3 positive3 onPiece3 ray4

theorem atPoint2 : quarticPoint rows96 pt2 431103464169 500000000000 = true := by decide +kernel
theorem onPiece2 : quarticCheck rows96 q2 431103464169 500000000000 107997513009 125000000000 = true := by decide +kernel
theorem ray2 : RayOK 431103464169 500000000000 :=
  stepRay endpoint2 atPoint2 positive2 onPiece2 ray3

theorem atPoint1 : quarticPoint rows96 pt1 8281 10000 = true := by decide +kernel
theorem onPiece1 : quarticCheck rows96 q1 8281 10000 431103464169 500000000000 = true := by decide +kernel
theorem ray1 : RayOK 8281 10000 :=
  stepRay endpoint1 atPoint1 positive1 onPiece1 ray2

theorem atPoint0 : quarticPoint rows96 pt0 0 1 = true := by decide +kernel
theorem onPiece0 : quarticCheck rows96 q0 0 1 8281 10000 = true := by decide +kernel
theorem ray0 : RayOK 0 1 :=
  stepRay endpoint0 atPoint0 positive0 onPiece0 ray1

theorem spatial96 (y : ℝ) (hy : 0 ≤ y) :
    0 ≤ ev s96 y + 2 * Gsum rows96 (4*y) * ev t96 y :=
  ray0 y (by norm_num; linarith)

#print axioms spatial96
end WC
