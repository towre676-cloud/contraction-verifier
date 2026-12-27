From Coq Require Import Reals Lra.
Open Scope R_scope.
Definition feasible (u0 u1 u2 u3 u4:R) :=
 (-1 <= ((1)*(u0) + (1)*(u1) + (1)*(u3)) <= 1) /\
 (-1 <= ((1)*(u1) + (-1)*(u2) + (1)*(u4)) <= 1) /\
 (-1 <= ((2)*(u0) + (1)*(u2) + (-1)*(u3)) <= 1) /\
 (-1 <= ((1)*(u3) + (-1)*(u4)) <= 1) /\
 (-1 <= ((1)*(u4)) <= 1) /\
 (-1 <= ((2)*(u1) + (1)*(u4)) <= 1) /\
 (-1 <= ((1)*(u0) + (-1)*(u2)) <= 1).
Theorem support_0 : (forall u0 u1 u2 u3 u4, feasible u0 u1 u2 u3 u4 ->
  ((1)*(u0)) <= (1)) /\
  (exists u0 u1 u2 u3 u4, feasible u0 u1 u2 u3 u4 /\
  ((1)*(u0)) = (1)).
Proof. split.
 - unfold feasible. intros. lra.
 - exists (1),(-1),(0),(1),(1). unfold feasible. repeat split; lra.
Qed.
Theorem support_1 : (forall u0 u1 u2 u3 u4, feasible u0 u1 u2 u3 u4 ->
  ((1)*(u3)) <= (2)) /\
  (exists u0 u1 u2 u3 u4, feasible u0 u1 u2 u3 u4 /\
  ((1)*(u3)) = (2)).
Proof. split.
 - unfold feasible. intros. lra.
 - exists (0),(-1),(1),(2),(1). unfold feasible. repeat split; lra.
Qed.
Theorem support_2 : (forall u0 u1 u2 u3 u4, feasible u0 u1 u2 u3 u4 ->
  ((1)*(u1)) <= (1)) /\
  (exists u0 u1 u2 u3 u4, feasible u0 u1 u2 u3 u4 /\
  ((1)*(u1)) = (1)).
Proof. split.
 - unfold feasible. intros. lra.
 - exists (1/2),(1),(-1/2),(-1/2),(-1). unfold feasible. repeat split; lra.
Qed.
Theorem support_3 : (forall u0 u1 u2 u3 u4, feasible u0 u1 u2 u3 u4 ->
  ((1)*(u3) + (-1/2)*(u4)) <= (3/2)) /\
  (exists u0 u1 u2 u3 u4, feasible u0 u1 u2 u3 u4 /\
  ((1)*(u3) + (-1/2)*(u4)) = (3/2)).
Proof. split.
 - unfold feasible. intros. lra.
 - exists (0),(-1),(1),(2),(1). unfold feasible. repeat split; lra.
Qed.
Theorem support_4 : (forall u0 u1 u2 u3 u4, feasible u0 u1 u2 u3 u4 ->
  ((1)*(u2)) <= (7/5)) /\
  (exists u0 u1 u2 u3 u4, feasible u0 u1 u2 u3 u4 /\
  ((1)*(u2)) = (7/5)).
Proof. split.
 - unfold feasible. intros. lra.
 - exists (2/5),(-3/5),(7/5),(6/5),(1). unfold feasible. repeat split; lra.
Qed.
Theorem support_5 : (forall u0 u1 u2 u3 u4, feasible u0 u1 u2 u3 u4 ->
  ((2)*(u4)) <= (2)) /\
  (exists u0 u1 u2 u3 u4, feasible u0 u1 u2 u3 u4 /\
  ((2)*(u4)) = (2)).
Proof. split.
 - unfold feasible. intros. lra.
 - exists (0),(0),(0),(0),(1). unfold feasible. repeat split; lra.
Qed.
