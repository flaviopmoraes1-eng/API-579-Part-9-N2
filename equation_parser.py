import re
from typing import List

EQUATION_LINE_RE = re.compile(r"[^\n=]{0,200}=[^\n]{1,200}")

def extract_equations_from_text(text: str) -> List[str]:
    """Very small heuristic extractor: returns lines containing '='.

    This is a placeholder — we'll replace with robust parsing after reviewing
    the PDF's equation formatting (images, embedded fonts, etc.).
    """
    candidates = EQUATION_LINE_RE.findall(text)
    # simple cleanup
    cleaned = [c.strip() for c in candidates if any(ch.isdigit() for ch in c)]
    return cleaned
