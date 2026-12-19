"""Pastel lab theme: colours, fonts and the Qt stylesheet.

Every colour used by the app lives here, so restyling is a one-file edit.
"""
from __future__ import annotations

from pathlib import Path

from PyQt6.QtGui import QFont, QFontDatabase

C = dict(
    cream="#FFF8F1",
    card="#FFFFFF",
    card_line="#F3E9DF",
    lav50="#EEEDFE",
    lav75="#F6F5FF",
    lav100="#CECBF6",
    lav200="#AFA9EC",
    lav400="#7F77DD",
    lav600="#534AB7",
    ink="#3C3489",
    ink2="#7A74B8",
    mint50="#E1F5EE",
    mint200="#5DCAA5",
    mint800="#085041",
    coral50="#FAECE7",
    coral100="#F5C4B3",
    coral200="#F0997B",
    coral400="#D85A30",
    coral800="#712B13",
    pink100="#F4C0D1",
    blue200="#85B7EB",
    blue400="#378ADD",
    amber200="#EF9F27",
    amber50="#FAEEDA",
    amber800="#633806",
    screen="#26233F",
)

TISSUE_COLORS = {"WM": C["lav400"], "GM": C["mint200"], "CSF": C["blue400"], "fat": C["amber200"]}
TISSUE_NAMES = {"WM": "White matter", "GM": "Grey matter", "CSF": "CSF", "fat": "Fat"}
LESION_COLORS = {1.0: C["coral200"], 2.0: C["lav400"], 3.0: C["mint200"]}

CHIP_KINDS = {
    "lav": (C["lav50"], C["lav600"]),
    "mint": (C["mint50"], C["mint800"]),
    "coral": (C["coral50"], C["coral800"]),
    "amber": (C["amber50"], C["amber800"]),
}

PREFERRED_FONTS = ["Nunito", "Quicksand", "Varela Round", "Ubuntu", "Noto Sans", "DejaVu Sans"]


def load_font() -> str:
    """Register any font files in app/fonts and return the friendliest family available."""
    for path in (Path(__file__).parent / "fonts").glob("*.[ot]tf"):
        QFontDatabase.addApplicationFont(str(path))
    families = set(QFontDatabase.families())
    for name in PREFERRED_FONTS:
        if name in families:
            return name
    return QFont().defaultFamily()


def stylesheet(scale: float = 1.0) -> str:
    def px(value: float) -> str:
        return f"{round(value * scale)}px"

    chips = "\n".join(
        f'QLabel[chip="{kind}"] {{ background: {bg}; color: {fg}; border-radius: {px(13)};'
        f' padding: {px(6)} {px(13)}; font-weight: 700; font-size: {px(14)}; }}'
        for kind, (bg, fg) in CHIP_KINDS.items())
    return f"""
    QWidget {{ color: {C['ink']}; font-size: {px(14)}; }}
    QMainWindow, QWidget#root {{ background: {C['cream']}; }}
    QWidget#page {{ background: transparent; }}
    QFrame#sidebar {{ background: {C['lav50']}; border-radius: {px(28)}; }}
    QFrame#card {{ background: {C['card']}; border: 1px solid {C['card_line']}; border-radius: {px(24)}; }}
    QLabel#brand {{ font-size: {px(22)}; font-weight: 800; color: {C['lav600']}; }}
    QLabel#speech {{ background: {C['card']}; border-radius: {px(14)}; padding: {px(8)} {px(10)};
                    color: {C['ink2']}; font-size: {px(13)}; }}
    QLabel#h1 {{ font-size: {px(30)}; font-weight: 800; color: {C['ink']}; }}
    QLabel#sub {{ font-size: {px(15)}; color: {C['ink2']}; }}
    QLabel#h2 {{ font-size: {px(17)}; font-weight: 800; color: {C['ink']}; }}
    QLabel#hint {{ font-size: {px(13)}; color: {C['ink2']}; }}
    QLabel#big {{ font-size: {px(44)}; font-weight: 800; color: {C['lav600']}; }}
    QLabel#tick {{ font-size: {px(12)}; color: {C['ink2']}; }}
    QLabel#footer {{ font-size: {px(12)}; color: {C['ink2']}; }}
    {chips}
    QPushButton#nav {{ text-align: left; padding: {px(11)} {px(16)}; border-radius: {px(16)};
                      border: none; background: transparent; font-size: {px(15)}; font-weight: 600; }}
    QPushButton#nav:hover {{ background: {C['lav75']}; }}
    QPushButton#nav:checked {{ background: {C['card']}; color: {C['lav600']}; font-weight: 800; }}
    QPushButton#pill {{ border: none; border-radius: {px(14)}; padding: {px(9)} {px(18)};
                       background: {C['lav50']}; font-weight: 700; font-size: {px(14)}; }}
    QPushButton#pill:hover {{ background: {C['lav100']}; }}
    QPushButton#pill:checked {{ background: {C['lav600']}; color: white; }}
    QPushButton#pill[live="true"] {{ background: {C['coral50']}; color: {C['coral800']}; }}
    QPushButton#pill[live="true"]:checked {{ background: {C['coral200']}; color: white; }}
    QPushButton#primary {{ border: none; border-radius: {px(16)}; padding: {px(10)} {px(22)};
                          background: {C['coral200']}; color: white; font-weight: 800; font-size: {px(15)}; }}
    QPushButton#primary:hover {{ background: {C['coral400']}; }}
    QPushButton#primary:disabled {{ background: {C['coral100']}; }}
    QPushButton#soft {{ border: 2px solid {C['lav100']}; border-radius: {px(13)}; padding: {px(8)} {px(14)};
                       background: transparent; font-weight: 700; font-size: {px(13)}; }}
    QPushButton#soft:hover {{ background: {C['lav75']}; }}
    QPushButton#soft:checked {{ background: {C['coral50']}; border-color: {C['coral200']}; color: {C['coral800']}; }}
    QToolButton#thumb {{ border: 3px solid transparent; border-radius: {px(14)}; padding: {px(2)};
                        background: transparent; font-size: {px(12)}; font-weight: 700; }}
    QToolButton#thumb:hover {{ background: {C['lav75']}; }}
    QToolButton#thumb:checked {{ border-color: {C['coral200']}; background: {C['coral50']}; }}
    QSpinBox {{ border: 2px solid {C['lav100']}; border-radius: {px(14)}; padding: {px(6)} {px(10)};
               background: white; font-size: {px(16)}; font-weight: 700; min-width: {px(70)}; }}
    QSpinBox:focus {{ border-color: {C['lav400']}; }}
    QComboBox {{ border: 2px solid {C['lav100']}; border-radius: {px(14)}; padding: {px(6)} {px(12)};
                background: white; font-size: {px(16)}; font-weight: 700; min-width: {px(70)}; }}
    QComboBox:focus {{ border-color: {C['lav400']}; }}
    QComboBox::drop-down {{ border: none; width: {px(22)}; }}
    QComboBox QAbstractItemView {{ background: white; border: 2px solid {C['lav100']}; border-radius: 10px;
                                  selection-background-color: {C['lav50']}; selection-color: {C['ink']}; padding: 4px; }}
    QSlider::groove:horizontal {{ height: {px(12)}; background: {C['lav50']}; border-radius: {px(6)}; }}
    QSlider::sub-page:horizontal {{ background: {C['lav200']}; border-radius: {px(6)}; }}
    QSlider::handle:horizontal {{ background: {C['coral200']}; border: {px(4)} solid white;
                                 width: {px(26)}; height: {px(26)}; margin: -{px(11)} 0; border-radius: {px(15)}; }}
    QSlider::handle:horizontal:hover {{ background: {C['coral400']}; }}
    QToolTip {{ background: {C['ink']}; color: white; border: none; border-radius: 8px; padding: 6px; }}
    """
