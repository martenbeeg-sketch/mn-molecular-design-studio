"""Static presentation for native, keyboard-accessible Streamlit controls."""
from base64 import b64encode
from functools import lru_cache


def _protein():
    # Draw each turn in two passes so the rear face of the ribbon stays in shadow.
    body = '<path fill="none" stroke="#52a695" stroke-width="2.4" d="M7 56 Q4 22 17 20 L55 74 Q64 88 71 69 L46 18 Q43 2 62 12 L95 62 Q104 76 111 53"/>'
    for transform in ("translate(17 18) rotate(-35)", "translate(45 18) rotate(-27)", "translate(62 12) rotate(-34)"):
        body += f'<g transform="{transform}">'
        for i in range(5):
            body += f'<path transform="translate(0 {i*12})" fill="#14675e" d="M-11 0 Q-10 5 10 5 L11 12 Q-12 11 -11 5Z"/>'
        for i in range(5):
            body += f'<path transform="translate(0 {i*12})" fill="url(#fold)" d="M-11 0 C-11 -7 10 -7 10 -11 L11 -5 C10 1 -11 1 -11 6Z"/>'
        body += '</g>'
    return body


def _ensemble():
    return "".join(
        f'<path fill="none" stroke="{colour}" opacity=".72" stroke-width="1.55" '
        f'd="M3 {56+i*3} C26 {83-i*3} 33 {5+i*3} 14 {21+i} S75 {93-i*4} 61 {57+i*2} '
        f'S48 {4-i*2} 70 {16+i*2} S81 {91+i*3} 95 {68-i} S91 {25+i*2} 114 {30+i*3}"/>'
        for i, colour in zip(range(-4, 5), ("#65b6d2", "#4681c9", "#6a55ad")*3)
    )


def _compound():
    points = [(12, 49), (32, 32), (56, 41), (60, 67), (39, 81), (16, 73),
              (76, 25), (100, 34), (81, 5), (105, 61)]
    body = ('<path fill="none" stroke="#b35c28" stroke-width="3" '
            'd="M12 49 32 32 56 41 60 67 39 81 16 73Z M56 41 76 25 100 34 105 61 M76 25 81 5 '
            'M71 24 76 4 M19 51 33 39 M51 45 54 63 M37 75 22 70"/>')
    for i, (x, y) in enumerate(points):
        fill = "accent" if i in (0, 7, 8) else "atom"
        body += f'<circle cx="{x}" cy="{y}" r="6.8" fill="url(#{fill})"/>'
    return body


_ART = {
    "protein": (_protein, "#dcf4ea", "#b8dfd1", "#15584d"),
    "ensemble": (_ensemble, "#e4edff", "#cbd7f5", "#384f8d"),
    "small": (_compound, "#ffedd6", "#f0d7b6", "#89491c"),
}


@lru_cache(maxsize=1)
def home_style():
    style = """
    [class*="st-key-home-card-"] button {
        min-height: 146px; justify-content: flex-start; text-align: left;
        padding: 16px; border-radius: 14px; align-items: flex-end;
        background-position: right 6px top 3px, center;
        background-repeat: no-repeat; background-size: min(34%, 100px) auto, cover;
        transition: box-shadow .15s, border-color .15s;
    }
    [class*="st-key-home-card-"] button > div,
    .st-key-home-directory button > div {justify-content:flex-start; text-align:left; min-width:0}
    [class*="st-key-home-card-"] button > div > span,
    .st-key-home-directory button > div > span {justify-content:flex-start; min-width:0}
    [class*="st-key-home-card-"] button:hover {box-shadow: 0 3px 12px #20393015}
    [class*="st-key-home-card-"] button p {white-space: normal; font-size: .9rem; line-height: 1.55; text-align: left}
    [class*="st-key-home-card-"] button strong {font-size: 1.18rem; font-weight: 650}
    [class*="st-key-home-card-"] button em {display:block; font-size:.92rem; font-weight:600;
        font-style: normal; margin-bottom:30px}
    @media (max-width: 1100px) {
        [class*="st-key-home-card-"] button {padding: 11px}
        [class*="st-key-home-card-"] button strong {font-size:1.04rem}
        [class*="st-key-home-card-"] button p {font-size:.83rem}
    }
    @media (max-width: 640px) {
        [class*="st-key-home-card-"] button {min-height:96px; padding: 12px}
        [class*="st-key-home-card-"] button em {margin-bottom: 4px}
    }
    .st-key-home-directory {container-type:inline-size}
    .st-key-home-directory [data-testid="stHorizontalBlock"] {
        display:grid; grid-template-columns:minmax(0,1.1fr) minmax(0,1fr) 128px 32px;gap:.45rem}
    .st-key-home-directory [data-testid="stColumn"] {min-width:0!important;width:100%}
    @container (max-width:680px) {
        .st-key-home-directory [data-testid="stHorizontalBlock"] {
            grid-template-columns:minmax(0,1fr) 118px 30px;gap:0; padding-block:.24rem}
        .st-key-home-directory [data-testid="stColumn"]:nth-child(2) {grid-column:1;grid-row:2}
        .st-key-home-directory [data-testid="stColumn"]:nth-child(3) {grid-column:2;grid-row:1/3}
        .st-key-home-directory [data-testid="stColumn"]:last-child {grid-column:3;grid-row:1/3}
    }
    .st-key-home-directory [data-testid="stVerticalBlock"] {gap: .26rem}
    .st-key-home-directory [data-testid="stHorizontalBlock"] {border-bottom:1px solid #87978b30}
    .st-key-home-directory button p {white-space:nowrap; text-overflow:ellipsis; overflow:hidden}
    .st-key-home-directory button [data-testid="stMarkdownContainer"] {min-width:0}
    .st-key-home-directory button {justify-content:flex-start; font-weight:550; min-width:0}
    .st-key-home-directory [class*="st-key-home-star-"] button {color:#a6610b}
    .st-key-home-directory [class*="st-key-home-star-"] button p {font-size:1.32rem}
    .st-key-home-directory [data-testid="stCaptionContainer"] p {
        overflow:hidden; white-space:nowrap; text-overflow:ellipsis}
    """
    for key, (_, tint, border, ink) in _ART.items():
        style += f"""
        .st-key-home-card-{key} button {{
            background-image: url(data:image/svg+xml;base64,{_image(key)}), linear-gradient(40deg,#fff,{tint});
            border-color: {border}; color:{ink};
        }}
        .st-key-home-card-{key} button:hover {{border-color:{ink}; color:{ink}}}
        """
    return "<style>" + style + "</style>"


@lru_cache(maxsize=3)
def _image(key):
    drawing = _ART[key][0]()
    svg = f"""<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 -3 120 96">
        <defs>
        <linearGradient id="fold"><stop stop-color="#1b8c76"/><stop offset=".5" stop-color="#74d2b2"/>
        <stop offset="1" stop-color="#248970"/></linearGradient>
        <radialGradient id="atom" cx=".35" cy=".28" r=".75"><stop stop-color="#ffdc8d"/>
        <stop offset="1" stop-color="#ce681c"/></radialGradient>
        <radialGradient id="accent" cx=".35" cy=".28" r=".75"><stop stop-color="#f8a88a"/>
        <stop offset="1" stop-color="#b3371b"/></radialGradient></defs>{drawing}</svg>"""
    return b64encode(svg.encode()).decode()


@lru_cache(maxsize=1)
def workspace_style():
    style = """
    .stMarkdown h4 {overflow-wrap:anywhere}
    .st-key-browser-heading,.st-key-shortlist-rows,.st-key-browser-navigation {container-type:inline-size}
    .st-key-browser-heading h1 {font-size:clamp(1.7rem, 3vw, 2.2rem);padding-block:.25rem}
    .st-key-browser-heading h3 {font-size:1.55rem;padding-block:.3rem;display:flex;align-items:center;gap:.65rem}
    .st-key-browser-heading h3::before, .shortlist-info::before {
        content:"";width:48px;height:44px;background:var(--art) center / 85% auto no-repeat,var(--tint);
        border-radius:11px;border:1px solid var(--edge);flex:none}
    .st-key-shortlist-rows [data-testid="stHorizontalBlock"] {
        display:grid;grid-template-columns:26px minmax(0,1fr) 90px 90px 196px 36px;
        padding:.75rem .45rem;border-bottom:1px solid #87978b38}
    .st-key-shortlist-rows [data-testid="stColumn"] {min-width:0!important;width:100%}
    .shortlist-info {display:flex;gap:.85rem;align-items:center;overflow-wrap:anywhere;line-height:1.4}
    .shortlist-info strong {font-weight:600}
    .shortlist-info .detail {opacity:.78;font-size:.88rem;margin-top:.18rem}
    .shortlist-info.other::before,.shortlist-info.preview::before {display:none}
    .shortlist-info img {width:96px;height:70px;object-fit:contain;background:white;border-radius:9px;
        border:1px solid #87978b38;flex:none}
    .shortlist-info .facts {display:flex;flex-wrap:wrap;gap:.32rem;margin-top:.32rem}
    .shortlist-info .facts span {background:var(--tint,#85958515);font-size:.8rem;border-radius:5px;
        padding:.1rem .42rem;font-variant-numeric:tabular-nums}
    .shortlist-info .facts .decision {border-left:3px solid;font-weight:600;background:#85958515}
    @container (max-width:855px) {
        :is(.st-key-browser-heading,.st-key-browser-navigation) > div > .stHorizontalBlock > .stColumn {
            flex:1 1 100%;min-width:0}
        .st-key-browser-heading > div > .stHorizontalBlock {gap:.4rem}
        .st-key-browser-heading .stHorizontalBlock .stColumn .stHorizontalBlock {justify-content:flex-start}
    }
    @container (max-width:890px) {
        .shortlist-info img {width:68px;height:56px}
        .st-key-shortlist-rows [data-testid="stHorizontalBlock"] {grid-template-columns:26px repeat(2,minmax(0,1fr)) 36px;gap:.2rem}
        .st-key-shortlist-rows [data-testid="stColumn"]:nth-child(2) {grid-column:2/4}
        .st-key-shortlist-rows [data-testid="stColumn"]:nth-child(3) {grid-column:2;grid-row:2}
        .st-key-shortlist-rows [data-testid="stColumn"]:nth-child(4) {grid-column:3;grid-row:2}
        .st-key-shortlist-rows [data-testid="stColumn"]:nth-child(5) {grid-column:2/4;grid-row:3}
        .st-key-shortlist-rows [data-testid="stColumn"]:last-child {grid-column:4;grid-row:1}
    }
    """
    for key, (_, tint, border, _) in _ART.items():
        style += f""".st-key-browser-title-{key},.shortlist-info.{key} {{
            --art:url(data:image/svg+xml;base64,{_image(key)});--tint:{tint};--edge:{border}}}"""
    return "<style>" + style + "</style>"
