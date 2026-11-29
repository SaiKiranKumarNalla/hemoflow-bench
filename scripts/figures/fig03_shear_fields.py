"""fig03: scalar shear rate (star units) of the same V1 runs as fig02."""
from fig02_velocity_fields import panel_figure
from style import shear_rate


def main():
    panel_figure("fig03_shear_fields", shear_rate, "γ̇* = γ̇ h₁ / U",
                 "Shear rate, V1 Newtonian runs (same runs as the velocity figure)", pct=99.0,
                 note="Parabolic-inlet wall value of the shear rate is 6. Colour scale clipped at the 99th percentile; central differences on the 256-px bundle grid.")


if __name__ == "__main__":
    main()
