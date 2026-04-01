```mermaid
flowchart TD
    A["All trait pairs\nn = 22,155"]

    A -->|"Step 1\nAll 6 rG significant ❘z❘ > 1.96\n(rG₁₁, rG₂₂, rG₁₂, rG₂₁, rGˣ, rGʸ)"| B["n = 7,391"]
    A -->|"excluded: 14,764"| X1:::excluded

    B -->|"Step 2\nrG₁₁ & rG₂₂ same sign"| C["n = 7,327"]
    B -->|"excluded: 64"| X2:::excluded

    C -->|"Step 3\nrG₁₂ & rG₂₁ inside\n[rG_lo − 1.96·SE, rG_hi + 1.96·SE]"| D["n = 7,209"]
    C -->|"excluded: 118"| X3:::excluded

    D -->|"Asymmetry test\nΔ = rG₁₂ − rG₂₁\nz = Δ / √(SE₁₂² + SE₂₁²)\nFDR correction (BH)"| E["FDR < 0.05\nn = 498"]
    D -->|"FDR ≥ 0.05\nn = 6,711"| NS["Non-significant"]:::nonsig

    E -->|"Step 4 (classification)\nrGˣ > 0.8 & rGʸ > 0.8"| RHO["rho\nn = 243"]:::rho
    E -->|"rGˣ ≤ 0.8 or rGʸ ≤ 0.8"| SIG["Significant\nn = 255"]:::sig

    RHO --> F["Stage annotation\n(exposure / outcome onset stage)"]
    SIG --> F
    NS  --> F

    F -->|"2×2 Chi-square\n(Significant+rho vs Non-sig)\nby stage"| G["Mosaic plot\n(3-category)"]

    classDef excluded fill:#f5f5f5,stroke:#ccc,color:#999
    classDef rho      fill:#71B436,stroke:#5a9028,color:#fff
    classDef sig      fill:#BEEB9F,stroke:#9cc97a,color:#333
    classDef nonsig   fill:#E5E3DD,stroke:#c4c2bb,color:#333
```
