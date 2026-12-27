From Coq Require Import Reals Lra.
Open Scope R_scope.

Definition f (x:R) := x^3-x^5/4.
Definition gap (m d:R) := (f (m+d)-f (m-d))/2.

Lemma center_bound m d : 0<=d -> -1<=m+d<=1 -> -1<=m-d<=1 ->
 d^3-d^5/4<=gap m d.
Proof.
 intros D X Y.
 assert (A:(m+d)^2<=1) by nra.
 assert (B:(m-d)^2<=1) by nra.
 assert (H:0<=3-5*m^2/4-5*d^2/2) by nra.
 assert (P:0<=d*m^2) by nra.
 pose proof (Rmult_le_pos _ _ P H). unfold gap,f. nra.
Qed.

Lemma opposite d : gap 0 d = d^3-d^5/4.
Proof. unfold gap,f;field. Qed.
Lemma global_fails : gap 0 1 < 1^3.
Proof. rewrite opposite. lra. Qed.

(* For any relative tolerance, the cubed risk divided by noise
   is between one and one plus that tolerance for all sufficiently small noise. *)
Theorem quintic_leading : forall eta:R, 0<eta ->
 exists delta:R, 0<delta /\ forall e:R, 0<e<delta ->
 (forall m d:R, 0<=d -> -1<=m+d<=1 -> -1<=m-d<=1 ->
   Rabs (gap m d)<=e -> d^3 <= (1+eta)*e) /\
 (exists d:R, 0<=d<=1 /\ Rabs (gap 0 d)<=e /\ d^3=e).
Proof.
 intros eta H. set (s:=Rmin 1 eta).
 assert (S:0<s) by (unfold s,Rmin;destruct Rle_dec;lra).
 assert (L:s<=1) by apply Rmin_l.
 assert (J:s<=eta) by apply Rmin_r.
 exists (s^3/2). split; [pose proof (pow_lt s 3 S);lra|].
 intros e E. split.
 - intros m d D X Y G. pose proof (center_bound m d D X Y).
   pose proof (Rle_abs (gap m d)).
   assert (I:d<=1) by lra.
   assert (A:d^2<=1) by nra.
   assert (B:0<=d^3) by (apply pow_le; lra).
   assert (Z:d^5<=d^3) by (pose proof (Rmult_le_compat_l _ _ _ B A);nra).
   assert (U:d<=s).
   { destruct (Rle_dec d s);[assumption|].
     pose proof (pow_incr s d 3 ltac:(lra)). lra. }
   assert (V:d^2<=eta) by nra.
   pose proof (Rmult_le_compat_l _ _ _ B V).
   assert (W:d^3<=2*e) by lra.
   pose proof (Rmult_le_compat_l _ _ _ (Rlt_le _ _ H) W). nra.
 - set (d:=Rpower e (/ INR 3)).
   assert (P:0<d) by (unfold d,Rpower;apply exp_pos).
   assert (F:d^3=e).
   { rewrite <- Rpower_pow by exact P. unfold d. rewrite Rpower_mult.
     rewrite Rinv_l by (simpl;lra). apply Rpower_1;lra. }
   assert (I:d<=1).
   { destruct (Rle_dec d 1);[assumption|].
     pose proof (pow_incr s d 3 ltac:(lra)). lra. }
   exists d. rewrite opposite. split; [lra|]. split;[|exact F].
   apply Rabs_le. assert (Y:d^2<=1) by nra.
   pose proof (pow_le d 5 ltac:(lra)).
   pose proof (Rmult_le_compat_l _ _ _ (pow_le d 3 ltac:(lra)) Y). nra.
Qed.
Print Assumptions quintic_leading.
