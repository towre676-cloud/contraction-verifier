From Coq Require Import Reals Lra Lia.
Open Scope R_scope.

Definition deg (k:nat) := S (2*k).
Lemma odd_neg (a:R) k : (-a)^(deg k) = -a^(deg k).
Proof.
 replace (-a) with ((-1)*a) by ring.
 unfold deg. rewrite Rpow_mult_distr, pow_1_odd. ring.
Qed.

Lemma centered a b k : 0<=a -> 0<=b ->
  2*b^(deg k) <= (a+b)^(deg k) - (a-b)^(deg k).
Proof.
 intros A B. induction k.
 - change (2*b^1 <= (a+b)^1 - (a-b)^1). lra.
 - assert (H:0 <= (a+b)^(deg k) + (a-b)^(deg k)).
   { pose proof (pow_maj_Rabs (a+b) (-(a-b)) (deg k) (Rabs_le (-(a-b)) (a+b) ltac:(lra))) as E.
     rewrite odd_neg in E. lra. }
   replace (deg (S k)) with (S (S (deg k))) by (unfold deg; lia).
   repeat rewrite <- tech_pow_Rmult.
   pose proof (pow_le b (deg k) B).
   pose proof (Rmult_le_compat_l (b*b) _ _ (Rle_0_sqr b) IHk).
   pose proof (Rmult_le_pos (a*a) ((a+b)^(deg k)-(a-b)^(deg k)) (Rle_0_sqr a) ltac:(lra)).
   pose proof (Rmult_le_pos (a*b) _ (Rmult_le_pos _ _ A B) H).
   nra.
Qed.

Lemma oriented x y k : y<=x -> 2*((x-y)/2)^(deg k)<= x^(deg k)-y^(deg k).
Proof.
 intro E. destruct (Rle_dec 0 (x+y)).
 - pose proof (centered ((x+y)/2) ((x-y)/2) k ltac:(lra) ltac:(lra)) as H.
   replace ((x+y)/2+(x-y)/2) with x in H by field.
   replace ((x+y)/2-(x-y)/2) with y in H by field. exact H.
 - pose proof (centered (-(x+y)/2) ((x-y)/2) k ltac:(lra) ltac:(lra)) as H.
   replace (-(x+y)/2+(x-y)/2) with (-y) in H by field.
   replace (-(x+y)/2-(x-y)/2) with (-x) in H by field.
   rewrite !odd_neg in H. lra.
Qed.

Theorem odd_gap x y k :
 (Rabs (x-y)/2)^(deg k) <= Rabs (x^(deg k)-y^(deg k))/2.
Proof.
 destruct (Rle_dec y x).
 - rewrite (Rabs_right (x-y)) by lra.
   pose proof (oriented x y k r). pose proof (Rle_abs (x^(deg k)-y^(deg k))). lra.
 - rewrite (Rabs_left (x-y)) by lra. replace (-(x-y)) with (y-x) by ring.
   rewrite Rabs_minus_sym. pose proof (oriented y x k ltac:(lra)).
   pose proof (Rle_abs (y^(deg k)-x^(deg k))). lra.
Qed.

Definition root (k:nat) (t:R) :=
 if Req_EM_T t 0 then 0 else Rpower t (/ INR (deg k)).
Lemma root_ok k t : 0<=t -> 0<=root k t /\ (root k t)^(deg k)=t.
Proof.
 intros P. unfold root. destruct (Req_EM_T t 0).
 - subst. split; [lra|apply pow_ne_zero; unfold deg; lia].
 - assert (U:0 < Rpower t (/ INR (deg k))) by (unfold Rpower;apply exp_pos).
   split; [lra|]. rewrite <- Rpower_pow by exact U. rewrite Rpower_mult.
   assert (I:0 < INR (deg k)) by (apply lt_0_INR; unfold deg; lia).
   rewrite Rinv_l by lra. apply Rpower_1; lra.
Qed.

Definition row k (x:nat->R) (a:R) i := (x (S i))^(deg k)-(x i)^(deg k)+a.
Definition admissible (n:nat) (x:nat->R) (a:R) :=
 x O=0 /\ Rabs a<=1 /\ forall i, (i<=n)%nat -> Rabs (x i)<=1.
Definition compatible n k e x a y b :=
 admissible n x a /\ admissible n y b /\ Rabs (a-b)<=2*e /\
 forall i, (i<n)%nat -> Rabs (row k x a i-row k y b i)<=2*e.

Lemma upper n k e x a y b : compatible n k e x a y b ->
 forall i, (i<=n)%nat -> (Rabs (x i-y i)/2)^(deg k)<=2*INR i*e.
Proof.
 intros [[X _] [[Y _] [A B]]] i I.
 apply Rle_trans with (r2:=Rabs ((x i)^(deg k)-(y i)^(deg k))/2).
 apply odd_gap.
 induction i.
 - rewrite X,Y,Rminus_diag_eq by reflexivity. rewrite Rabs_R0. simpl. lra.
 - specialize (IHi ltac:(lia)). specialize (B i ltac:(lia)).
   set (D:=row k x a i-row k y b i).
   set (V:=(x i)^(deg k)-(y i)^(deg k)).
   replace ((x (S i))^(deg k)-(y (S i))^(deg k)) with (D+V+(b-a)) by
      (unfold D,V,row; ring).
   pose proof (Rabs_triang (D+V) (b-a)) as T.
   rewrite Rabs_minus_sym in T.
   pose proof (Rabs_triang D V). rewrite S_INR. unfold D,V in *. lra.
Qed.

Definition extremal k e (i:nat) := root k (2*INR i*e).
Lemma lift_ok k e i : 0<=e -> 0<=extremal k e i /\
 (extremal k e i)^(deg k)=2*INR i*e.
Proof. intros. apply root_ok. pose proof (pos_INR i). nra. Qed.

Theorem attain n k e : (0<n)%nat -> 0<=e -> 2*INR n*e<=1 ->
 exists x a y b, compatible n k e x a y b /\
 (Rabs (x n-y n)/2)^(deg k)=2*INR n*e.
Proof.
 intros N E H. set (z:=extremal k e).
 assert (Z:z O=0).
 { unfold z,extremal,root. destruct (Req_EM_T _ _); [reflexivity|simpl in *;lra]. }
 assert (M:forall i, (i<=n)%nat -> Rabs (z i)<=1).
 { intros i I. pose proof (lift_ok k e i E) as [P Q]. unfold z.
   rewrite Rabs_right by lra. destruct (Rle_dec (extremal k e i) 1); [assumption|].
   pose proof (Rlt_pow_R1 (extremal k e i) (deg k) ltac:(lra) ltac:(unfold deg;lia)).
   pose proof (le_INR _ _ I). nra. }
 assert (P:1<=INR n) by (change (INR 1<=INR n); apply le_INR; lia).
 assert (U:e<=1) by nra.
 exists z,(-e),(fun i=> -z i),e. split.
 - unfold compatible,admissible. repeat split.
   + exact Z.
   + apply Rabs_le; lra.
   + exact M.
   + rewrite Z; ring.
   + apply Rabs_le; lra.
   + intros i I. rewrite Rabs_Ropp. exact (M i I).
   + apply Rabs_le; lra.
   + intros i I. unfold row,z. rewrite !odd_neg, (proj2 (lift_ok k e (S i) E)),
       (proj2 (lift_ok k e i E)),S_INR. apply Rabs_le; nra.
 - unfold z. destruct (lift_ok k e n E) as [A B].
   rewrite Rabs_right by lra.
   replace ((extremal k e n - - extremal k e n)/2) with (extremal k e n) by field.
   exact B.
Qed.

Definition maximal (n k:nat) (e M:R) :=
 (forall x a y b, compatible n k e x a y b ->
   forall i, (i<=n)%nat -> (Rabs (x i-y i)/2)^(deg k)<=M) /\
 (exists x a y b, compatible n k e x a y b /\
   (Rabs (x n-y n)/2)^(deg k)=M).
Theorem exact_path n k e : (0<n)%nat -> 0<=e -> 2*INR n*e<=1 ->
 maximal n k e (2*INR n*e).
Proof.
 intros N E H. split.
 - intros x a y b Q i I. pose proof (upper n k e x a y b Q i I).
   pose proof (le_INR _ _ I). nra.
 - apply attain; assumption.
Qed.

(* Unbounded dimension. The concrete checks remain symbolic in the noise. *)
Corollary cubic_4096 e : 0<=e -> 8192*e<=1 ->
 maximal 4096 1 e (8192*e).
Proof.
 intros P Q.
 assert (U:2*INR 4096=8192).
 { rewrite INR_IZR_INZ. replace (Z.of_nat 4096) with 4096%Z by reflexivity. lra. }
 rewrite <- U in Q |- *. apply exact_path; [lia|assumption|assumption].
Qed.

(* A nontrivial joint-gain constant. Observations (g*x+a, a),
   g=2+a in [1,3], blind a in [-1,1]. The sharp leading constant is 3. *)
Definition linear (x a:R) := (2+a)*x+a.
Lemma linear_upper x a y b e :
 -1<=x<=1 -> -1<=y<=1 -> -1<=a<=1 -> -1<=b<=1 ->
 Rabs (linear x a-linear y b)<=2*e -> Rabs (a-b)<=2*e ->
 Rabs (x-y)/2<=3*e.
Proof.
 intros X Y A B L D.
 assert (T: forall v, Rabs v<=2*e -> -2*e<=v<=2*e).
 { intros v V. pose proof (Rle_abs v). pose proof (Rle_abs (-v)).
   rewrite Rabs_Ropp in *. lra. }
 apply T in L. apply T in D. unfold linear in L.
 assert (P: -4*e <= (a-b)*(1+y) <=4*e).
 { split; nra. }
 assert (F: -6*e <= (2+a)*(x-y) <=6*e) by nra.
 assert (R: Rabs (x-y)<=6*e).
 { apply Rabs_le. destruct (Rle_dec x y); split; nra. }
 lra.
Qed.
Lemma linear_lower e : 0<e -> 4*e<=1 ->
 exists x a y b, -1<=x<=1 /\ -1<=y<=1 /\ -1<=a<=1 /\ -1<=b<=1 /\
 Rabs (linear x a-linear y b)<=2*e /\ Rabs (a-b)<=2*e /\
 Rabs (x-y)/2=3*e/(1+2*e).
Proof.
 intros E H.
 exists 1,(-1),(1-6*e/(1+2*e)),(-1+2*e).
 assert (D:0<1+2*e) by lra.
 assert (U:0<=6*e/(1+2*e)<=2).
 { split; [unfold Rdiv;apply Rmult_le_pos;[lra|left;apply Rinv_0_lt_compat;lra]|apply Rmult_le_reg_r with (r:=1+2*e); [lra|replace (6*e/(1+2*e)*(1+2*e)) with (6*e) by (field;lra);lra]]. }
 assert (T:linear 1 (-1)-linear (1-6*e/(1+2*e)) (-1+2*e)=2*e)
   by (unfold linear; field; lra).
 rewrite T. repeat split; try lra; try (apply Rabs_le; lra).
 rewrite Rabs_right by lra. field; lra.
Qed.
Print Assumptions exact_path.
Print Assumptions linear_upper.
Print Assumptions linear_lower.

(* A limit certificate without assuming an extremizer exists. For each eta,
 every pair is bounded above and one pair exceeds (3-eta)*e. *)
Theorem linear_sharp : forall eta:R, 0<eta ->
 exists delta:R, 0<delta /\ forall e:R, 0<e<delta ->
 (forall x a y b:R, -1<=x<=1 -> -1<=y<=1 -> -1<=a<=1 -> -1<=b<=1 ->
 Rabs (linear x a-linear y b)<=2*e -> Rabs (a-b)<=2*e ->
 Rabs (x-y)/2<=3*e) /\
 (exists x a y b:R, -1<=x<=1 /\ -1<=y<=1 /\ -1<=a<=1 /\ -1<=b<=1 /\
 Rabs (linear x a-linear y b)<=2*e /\ Rabs (a-b)<=2*e /\
 (3-eta)*e<Rabs (x-y)/2).
Proof.
 intros eta H. exists (Rmin (1/4) (eta/6)). split.
 - unfold Rmin. destruct Rle_dec; lra.
 - intros e E. pose proof (Rmin_l (1/4) (eta/6)).
   pose proof (Rmin_r (1/4) (eta/6)). split.
   + intros. apply linear_upper with (a:=a) (b:=b);assumption.
   + destruct (linear_lower e ltac:(lra) ltac:(lra)) as
      [x [a [y [b [X [Y [A [B [C [D F]]]]]]]]]].
     exists x,a,y,b. split;[exact X|]. split;[exact Y|]. split;[exact A|].
     split;[exact B|]. split;[exact C|]. split;[exact D|]. rewrite F.
     apply Rmult_lt_reg_r with (r:=1+2*e);[lra|].
     replace (3*e/(1+2*e)*(1+2*e)) with (3*e) by (field;lra).
     assert (0<eta-6*e+2*eta*e) by nra.
     pose proof (Rmult_lt_0_compat e (eta-6*e+2*eta*e) ltac:(lra) H2). nra.
Qed.
Print Assumptions linear_sharp.
