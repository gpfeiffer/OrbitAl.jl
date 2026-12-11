# Coxeter Groups

!!! note
    This is an on-demand module. Load it with `using OrbitAl.coxeter`.

This module constructs finite Coxeter groups as permutation groups acting on their
root systems, and provides algorithms for lengths, reduced words, reflections,
parabolic subgroups, and conjugacy classes.

---

## Building a Coxeter Group

```@docs
OrbitAl.coxeter.coxeterGraph
OrbitAl.coxeter.coxeterMat
OrbitAl.coxeter.cartanMat
OrbitAl.coxeter.CoxeterGp
```

---

## Length and Words

```@docs
OrbitAl.coxeter.coxeterLength
OrbitAl.coxeter.coxeterWord
OrbitAl.coxeter.permCoxeterWord
OrbitAl.coxeter.reflections
```

---

## Parabolic Subgroups

```@docs
OrbitAl.coxeter.longestElt
OrbitAl.coxeter.parabolicTransversal
OrbitAl.coxeter.reducedWord
OrbitAl.coxeter.prefixes
OrbitAl.coxeter.prefixes_with_edges
```

---

## Weak Order Meets

After C. Gaetz and Y. Gao, *Separable elements and Bruhat orders*,
arXiv:2610.22857: the suffixes of `x` that are prefixes of `y` have a greatest
element in the Bruhat order, found by alternating two half-meets, each one pass
of the downward 0-Hecke action.  For `x = w^-1`, `y = w` this is the unique
longest involution prefix of `w`, which
[`longestInvolutionPrefix`](@ref) in the module `involution` computes by a
single map instead: `a ↦ br(a^-1, w)`, which drops the letters of a reduced
word for `a` that do not fire on `w` and reverses the rest.

```@docs
OrbitAl.coxeter.downAction
OrbitAl.coxeter.leftBruhatMeet
OrbitAl.coxeter.bruhatRightMeet
OrbitAl.coxeter.leftRightMeet
```

---

## Poincaré Polynomials

Polynomials are lists of coefficients, constant term first.

```@docs
OrbitAl.coxeter.qint
OrbitAl.coxeter.conv
OrbitAl.coxeter.lengthPoly
OrbitAl.coxeter.poincareByChain
OrbitAl.coxeter.coxeterNumber
```

---

## Shapes and Conjugacy

```@docs
OrbitAl.coxeter.shape(::OrbitAl.coxeter.ACoxeterGp, ::AbstractVector{<:Integer})
OrbitAl.coxeter.shape_with_edges
OrbitAl.coxeter.shape_with_transversal
OrbitAl.coxeter.parabolicComplement
OrbitAl.coxeter.shapes
OrbitAl.coxeter.coxeterConjugacyClasses
OrbitAl.coxeter.classReps(::OrbitAl.coxeter.ACoxeterGp)
OrbitAl.coxeter.cyclic_shifts
OrbitAl.coxeter.cyclic_shifts_with_edges
```
