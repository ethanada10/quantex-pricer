# QUANTEX Pricer 📈

Application de pricing financier ultra-complète avec backend C++ et frontend JavaScript.

🔗 **Live : [quantex-pricer.netlify.app](https://quantex-pricer.netlify.app)**

---

## Modèles disponibles

### Options
| Modèle | Type | Greeks |
|--------|------|--------|
| Black-Scholes | Analytique · Européen | Δ, Γ, Θ, ν, ρ, Vanna, Volga, Charm, Speed, Color, Ultima |
| Binomial CRR | Arbre · Européen & Américain | Δ, Γ, Θ |
| Monte Carlo GBM | Simulation · jusqu'à 100k paths | Δ, Γ, ν |
| Heston | Volatilité stochastique (MC) | — |
| Digital | Cash-or-Nothing · Asset-or-Nothing | Δ, Γ |
| Barrier | Down-and-Out · Down-and-In | Δ, Γ |
| Volatilité implicite | Newton-Raphson | — |

### Taux / Fixed Income
| Modèle | Outputs |
|--------|---------|
| Vasicek | Prix obligation, Yield, Duration, Convexité |
| CIR | Prix obligation, Yield, Duration, Convexité |
| Hull-White | Prix obligation, Yield, Prix swaption |

---

## Pages

- **Options** — Pricer multi-modèles avec Greeks complets
- **Taux** — Modèles de taux courts + courbe des taux
- **Greeks avancés** — Radar chart + évolution vs Spot + Theta decay
- **Scénarios** — Stress test + P&L attribution + Matrice Spot×Vol
- **Surface de Vol** — Smile, Skew, Heatmap volatilité implicite

---

## Architecture
```
Frontend (Netlify)          Backend (Render)
index.html (JS)    ←——→    pricer.cpp (C++)
                            Port auto via $PORT
```

- **Frontend** : HTML/CSS/JS vanilla + Chart.js
- **Backend** : Serveur HTTP C++ pur, zéro dépendance externe

---

## Lancer en local

### Backend C++
```bash
g++ -O2 -o pricer pricer.cpp -lm
./pricer
# → C++ Pricer backend running on port 8765
```

### Frontend
```bash
# Ouvrir index.html dans le navigateur
open index.html

# Ou avec un serveur local
python3 -m http.server 3000
```

> Sans le backend, l'app fonctionne automatiquement en mode fallback JavaScript.

---

## Déploiement

| Service | Usage | URL |
|---------|-------|-----|
| Netlify | Frontend | quantex-pricer.netlify.app |
| Render | Backend C++ | quantex-pricer.onrender.com |

---

## Greeks implémentés

| Greek | Formule | Description |
|-------|---------|-------------|
| Delta (Δ) | ∂V/∂S | Sensibilité au prix du sous-jacent |
| Gamma (Γ) | ∂²V/∂S² | Convexité par rapport au spot |
| Theta (Θ) | ∂V/∂t | Décroissance temporelle |
| Vega (ν) | ∂V/∂σ | Sensibilité à la volatilité |
| Rho (ρ) | ∂V/∂r | Sensibilité au taux d'intérêt |
| Vanna | ∂²V/∂S∂σ | Cross-sensibilité Spot/Vol |
| Volga | ∂²ν/∂σ² | Convexité par rapport à la vol |
| Charm | ∂²V/∂S∂t | Décroissance du Delta dans le temps |
| Speed | ∂³V/∂S³ | Dérivée troisième par rapport au spot |
| Color | ∂³V/∂S²∂t | Décroissance du Gamma dans le temps |
| Ultima | ∂³V/∂σ³ | Dérivée troisième par rapport à la vol |



