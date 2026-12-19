# VAI ArcSpring: Design Specification

## Register & Aesthetic
Precision ordnance and optical metrology bench. Smoked translucent polycarbonate clear-type cutaway housing paired with dark graphite tonal elevation, warm high-contrast off-white typography, and calibrated non-metallic VAI Yellow (`oklch(0.845 0.174 86)`) datum accents.

## Layout & Safe Areas
Asymmetric 1.64fr : 1fr primary bento grid with an unobstructed 3D viewport stage, paired with a dual-SVG polar wire cross-section and torsion continuity oscilloscope, a full-span closed-form theorem break, and a three-cell runtime kit deck.

## Accessibility & Motion
- Root `16px` rem scale, heading line-height `1.08`, body line-height `1.55`.
- Minimum `44x44` CSS px interactive hit targets (`WCAG 2.5.5 AAA`).
- Explicit `:focus-visible` yellow outlines, `@media (prefers-reduced-motion: reduce)` Tier-1 compliance, and `@media (forced-colors: active)` Windows High Contrast adaptation.
