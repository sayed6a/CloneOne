from __future__ import annotations

BRAND_BLUE = "#1565C0"
BRAND_CYAN = "#00A6D6"
BRAND_DARK = "#12355B"

def cloneone_logo_svg(width=250, height=70):
    """Inline SVG logo used in the Streamlit UI."""
    return f"""
    <svg width="{width}" height="{height}" viewBox="0 0 250 70" xmlns="http://www.w3.org/2000/svg" role="img" aria-label="CloneOne logo">
      <defs>
        <linearGradient id="g" x1="0" y1="0" x2="1" y2="1">
          <stop offset="0%" stop-color="{BRAND_BLUE}"/>
          <stop offset="100%" stop-color="{BRAND_CYAN}"/>
        </linearGradient>
      </defs>
      <g transform="translate(8,7)">
        <ellipse cx="24" cy="18" rx="15" ry="9" fill="none" stroke="url(#g)" stroke-width="3" transform="rotate(-35 24 18)"/>
        <ellipse cx="24" cy="34" rx="15" ry="9" fill="none" stroke="url(#g)" stroke-width="3" transform="rotate(35 24 34)"/>
        <circle cx="24" cy="26" r="3.3" fill="{BRAND_CYAN}"/>
        <path d="M10 12 C21 19, 28 32, 39 40" fill="none" stroke="{BRAND_BLUE}" stroke-width="2" opacity="0.75"/>
        <path d="M38 11 C29 18, 20 32, 10 41" fill="none" stroke="{BRAND_CYAN}" stroke-width="2" opacity="0.75"/>
      </g>
      <text x="58" y="34" font-family="Arial, Helvetica, sans-serif" font-size="27" font-weight="700" fill="{BRAND_DARK}">Clone</text>
      <text x="133" y="34" font-family="Arial, Helvetica, sans-serif" font-size="27" font-weight="700" fill="{BRAND_CYAN}">One</text>
      <text x="59" y="53" font-family="Arial, Helvetica, sans-serif" font-size="10.5" fill="#607D8B">Design • Build • Verify</text>
    </svg>
    """
