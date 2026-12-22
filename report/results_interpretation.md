# Results interpretation

## 1. Porosity lowers stiffness and strength
- Across all 117 scaffolds, porosity correlates negatively with elastic modulus
  (Spearman rho = -0.70) and compressive strength (rho = -0.74).
- A straight line on the pooled data explains only 46% (modulus) and 52% (strength)
  of the variation, because materials with very different properties are mixed together.
- Within each material the link is much stronger: rho = -0.84 to -0.95 for modulus and
  -0.72 to -0.90 for strength.

## 2. Effect size, after accounting for material
- In log-scale models adjusted for material and pore size (R-squared 0.988 for modulus,
  0.980 for strength), each +1 percentage point of porosity was associated with about
  7.9% lower modulus and about 5.9% lower strength (both p < 0.001).
- Pore size had no detectable effect once porosity and material were included
  (p = 0.65 for modulus, p = 0.96 for strength).

## 3. Power-law (Gibson-Ashby) behaviour
- Modulus scaled as (1 - porosity)^2.03 (95% CI 1.91 to 2.15).
- Strength scaled as (1 - porosity)^1.45 (95% CI 1.33 to 1.57).
- These match the classic open-cell foam exponents of about 2 and 1.5.

## 4. Materials differ strongly
- Kruskal-Wallis tests: p < 1e-13 for porosity, pore size, modulus and strength.
- Modulus ranking: hydroxyapatite > PLA > PCL > chitosan.
  Hydroxyapatite was about 28.5 times stiffer than PCL, PLA about 5.1 times stiffer,
  and chitosan about 6 times softer (fold change 0.17).
- Strength ranking is the same: hydroxyapatite about 6.2 times, PLA about 1.65 times,
  chitosan about 0.23 times the strength of PCL.
- Chitosan was the most porous and hydroxyapatite the least. Chitosan and PLA were the
  only pair not clearly different in porosity (adjusted p = 0.08).

## 5. The porosity effect is not identical across materials
- Percent change in modulus per +1% porosity ranged from -4.9% (hydroxyapatite) to
  -11.2% (chitosan); for strength, from -4.7% to -7.7%.
- The interaction tests were significant (modulus p = 2.5e-13, strength p = 3.3e-4).
- A likely reason is that a straight line fitted to log(modulus) is only an approximation
  of a power law. Its slope gets steeper as porosity rises, so more porous materials
  show larger percent drops.

## 6. How to read these results
- The data are simulated. The conclusions describe the analysis method and how the data
  were built, not real laboratory scaffolds.
- The pore-size finding (no effect) and the recovered exponents (2 and 1.5) are expected
  from the way the data were generated. They show the analysis can recover known
  relationships, which is the purpose of a simulated dataset.
