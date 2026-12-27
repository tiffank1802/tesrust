# Optimisation (`tesrust::optimization`)

Équivalent de `tespy.tools.optimization.OptimizationProblem`.

---

## Architecture

Le module découple la formulation du problème d'optimisation (bornes, contraintes, direction min/max, journalisation) de l'algorithme métaheuristique ou gradient externe :

- **Trait `OptimizationModel`** : implémenté par l'utilisateur autour de son `Network` pour évaluer un vecteur de variables de décision \\(x \in \mathbb{R}^n\\) et retourner les valeurs d'objectifs et de contraintes.
- **`Bounds`** : bornes inférieures et supérieures par variable.
- **`Constraint`** : contrainte d'inégalité \\(g(x) \le 0\\) ou d'égalité avec pénalité.
- **`OptimizationProblem`** : gère le vecteur plat de variables, le signe d'optimisation (minimisation / maximisation), le calcul de pénalités en cas de non-convergence du réseau et l'historique d'évaluation.

Ce module sert à la fois pour :
1. l'**optimisation de design** (maximiser le COP ou le rendement thermique sous contraintes de pincement),
2. le **calage de paramètres (*parameter fitting*)** sur données expérimentales en minimisant l'erreur quadratique.
