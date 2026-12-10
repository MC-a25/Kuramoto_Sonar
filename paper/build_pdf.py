"""
Genera paper/articulo.pdf a partir de paper/articulo.md.

Convertidor Markdown -> PDF autosuficiente usando reportlab. Soporta:
encabezados, parrafos, listas, bloques de codigo, tablas (pipe) e imagenes.
No pretende cubrir todo Markdown, solo lo que usa articulo.md.

Las formulas LaTeX ($...$) se dejan como texto plano (se limpian los
delimitadores y comandos mas comunes) para que el PDF sea legible sin un motor
de TeX.
"""

from __future__ import annotations

import os
import re

from reportlab.lib.pagesizes import A4
from reportlab.lib.units import cm
from reportlab.lib import colors
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib.enums import TA_JUSTIFY, TA_CENTER
from reportlab.platypus import (
    SimpleDocTemplate, Paragraph, Spacer, Image, Table, TableStyle,
    Preformatted, HRFlowable, KeepTogether,
)

HERE = os.path.dirname(os.path.abspath(__file__))
MD_PATH = os.path.join(HERE, "articulo.md")
PDF_PATH = os.path.join(HERE, "articulo.pdf")


# ---------------------------------------------------------------------------
# Limpieza ligera de inline-markdown y LaTeX a texto plano enriquecido.
# ---------------------------------------------------------------------------

_LATEX_REPLACEMENTS = [
    (r"\\approx", "~"), (r"\\le", "<="), (r"\\ge", ">="),
    (r"\\times", "x"), (r"\\cdot", "*"), (r"\\sum", "sum"),
    (r"\\int", "int"), (r"\\sqrt", "sqrt"), (r"\\pi", "pi"),
    (r"\\sigma", "sigma"), (r"\\mu", "mu"), (r"\\omega", "omega"),
    (r"\\theta", "theta"), (r"\\psi", "psi"), (r"\\Omega", "Omega"),
    (r"\\in", "in"), (r"\\quad", "   "), (r"\\,", " "),
    (r"\\!", ""), (r"\\left", ""), (r"\\right", ""),
    (r"\\langle", "<"), (r"\\rangle", ">"), (r"\\mathrm", ""),
    (r"\\text", ""), (r"\\dot\{(.+?)\}", r"d\1/dt"), (r"\\dot", "d/dt "),
    (r"\\tfrac\{(.+?)\}\{(.+?)\}", r"(\1)/(\2)"),
    (r"\\frac\{(.+?)\}\{(.+?)\}", r"(\1)/(\2)"),
    (r"\\mathcal", ""),
]


def inline(text: str) -> str:
    """Convierte marcas inline de Markdown a tags <b>/<i> y limpia LaTeX."""
    # Formulas: quitar delimitadores $...$ y $$...$$, limpiar comandos.
    def clean_math(m):
        s = m.group(1)
        for pat, rep in _LATEX_REPLACEMENTS:
            s = re.sub(pat, rep, s)
        s = s.replace("{", "").replace("}", "").replace("\\", "")
        s = s.replace("_", "").replace("^", "^")
        return s

    text = re.sub(r"\$\$(.+?)\$\$", clean_math, text)
    text = re.sub(r"\$(.+?)\$", clean_math, text)

    # Escapar caracteres XML antes de meter tags propios.
    text = text.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")

    # negrita **x** y cursiva *x* / _x_
    text = re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", text)
    text = re.sub(r"(?<!\*)\*(?!\*)(.+?)(?<!\*)\*(?!\*)", r"<i>\1</i>", text)
    # codigo inline `x`
    text = re.sub(r"`(.+?)`", r'<font face="Courier">\1</font>', text)
    return text


# ---------------------------------------------------------------------------
# Estilos
# ---------------------------------------------------------------------------

def build_styles():
    ss = getSampleStyleSheet()
    styles = {}
    styles["title"] = ParagraphStyle(
        "title", parent=ss["Title"], fontSize=17, leading=21,
        spaceAfter=10, alignment=TA_CENTER)
    styles["subtitle"] = ParagraphStyle(
        "subtitle", parent=ss["Normal"], fontSize=10.5, leading=14,
        alignment=TA_CENTER, textColor=colors.HexColor("#444444"), spaceAfter=4)
    styles["h1"] = ParagraphStyle(
        "h1", parent=ss["Heading1"], fontSize=14, leading=18,
        spaceBefore=16, spaceAfter=7, textColor=colors.HexColor("#1a3c5e"))
    styles["h2"] = ParagraphStyle(
        "h2", parent=ss["Heading2"], fontSize=12, leading=15,
        spaceBefore=11, spaceAfter=5, textColor=colors.HexColor("#245077"))
    styles["h3"] = ParagraphStyle(
        "h3", parent=ss["Heading3"], fontSize=10.5, leading=13,
        spaceBefore=8, spaceAfter=4, textColor=colors.HexColor("#2a5a84"))
    styles["body"] = ParagraphStyle(
        "body", parent=ss["Normal"], fontSize=9.5, leading=13.5,
        alignment=TA_JUSTIFY, spaceAfter=5)
    styles["bullet"] = ParagraphStyle(
        "bullet", parent=styles["body"], leftIndent=14, bulletIndent=4,
        spaceAfter=2)
    styles["caption"] = ParagraphStyle(
        "caption", parent=ss["Normal"], fontSize=8.5, leading=11,
        alignment=TA_JUSTIFY, textColor=colors.HexColor("#333333"),
        spaceBefore=3, spaceAfter=9, leftIndent=8, rightIndent=8)
    styles["code"] = ParagraphStyle(
        "code", parent=ss["Code"], fontSize=8, leading=10,
        backColor=colors.HexColor("#f4f4f4"), borderPadding=6,
        leftIndent=4, spaceBefore=4, spaceAfter=8)
    styles["quote"] = ParagraphStyle(
        "quote", parent=styles["body"], leftIndent=12, rightIndent=8,
        textColor=colors.HexColor("#555555"), borderPadding=4,
        backColor=colors.HexColor("#fbf7e8"), spaceBefore=4, spaceAfter=8)
    styles["tablecell"] = ParagraphStyle(
        "tablecell", parent=ss["Normal"], fontSize=8, leading=10)
    styles["tablehdr"] = ParagraphStyle(
        "tablehdr", parent=ss["Normal"], fontSize=8, leading=10,
        textColor=colors.white, fontName="Helvetica-Bold")
    return styles


# ---------------------------------------------------------------------------
# Parser de bloques
# ---------------------------------------------------------------------------

def parse(md_text, styles):
    flow = []
    lines = md_text.split("\n")
    i = 0
    n = len(lines)
    first_h1_seen = False

    def add_table(rows):
        # rows: lista de listas de celdas (strings). Primera fila = header.
        if not rows:
            return
        header, *data = rows
        ncols = len(header)
        table_data = []
        table_data.append([Paragraph(inline(c), styles["tablehdr"]) for c in header])
        for r in data:
            r = (r + [""] * ncols)[:ncols]
            table_data.append([Paragraph(inline(c), styles["tablecell"]) for c in r])
        avail = A4[0] - 4 * cm
        col_w = avail / ncols
        t = Table(table_data, colWidths=[col_w] * ncols, hAlign="LEFT")
        t.setStyle(TableStyle([
            ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#245077")),
            ("GRID", (0, 0), (-1, -1), 0.4, colors.HexColor("#bbbbbb")),
            ("ROWBACKGROUNDS", (0, 1), (-1, -1),
             [colors.white, colors.HexColor("#f2f6fa")]),
            ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
            ("TOPPADDING", (0, 0), (-1, -1), 3),
            ("BOTTOMPADDING", (0, 0), (-1, -1), 3),
            ("LEFTPADDING", (0, 0), (-1, -1), 5),
            ("RIGHTPADDING", (0, 0), (-1, -1), 5),
        ]))
        flow.append(t)
        flow.append(Spacer(1, 8))

    while i < n:
        line = lines[i]
        stripped = line.strip()

        # Linea en blanco
        if not stripped:
            i += 1
            continue

        # Regla horizontal
        if re.match(r"^---+$", stripped):
            flow.append(Spacer(1, 2))
            flow.append(HRFlowable(width="100%", thickness=0.6,
                                   color=colors.HexColor("#cccccc")))
            flow.append(Spacer(1, 4))
            i += 1
            continue

        # Bloque de codigo ```
        if stripped.startswith("```"):
            i += 1
            buf = []
            while i < n and not lines[i].strip().startswith("```"):
                buf.append(lines[i])
                i += 1
            i += 1  # cerrar
            code = "\n".join(buf)
            flow.append(Preformatted(code, styles["code"]))
            continue

        # Imagen ![alt](path)
        m_img = re.match(r"^!\[(.*?)\]\((.+?)\)\s*$", stripped)
        if m_img:
            path = m_img.group(2)
            abspath = os.path.normpath(os.path.join(HERE, path))
            if os.path.exists(abspath):
                from reportlab.lib.utils import ImageReader
                iw, ih = ImageReader(abspath).getSize()
                max_w = A4[0] - 4 * cm
                w = min(max_w, 15 * cm)
                h = w * ih / iw
                flow.append(Spacer(1, 4))
                flow.append(Image(abspath, width=w, height=h))
            i += 1
            continue

        # Encabezados
        m_h = re.match(r"^(#{1,6})\s+(.*)$", stripped)
        if m_h:
            level = len(m_h.group(1))
            txt = m_h.group(2)
            if level == 1 and not first_h1_seen:
                flow.append(Paragraph(inline(txt), styles["title"]))
                first_h1_seen = True
            elif level == 1:
                flow.append(Paragraph(inline(txt), styles["h1"]))
            elif level == 2:
                flow.append(Paragraph(inline(txt), styles["h2"]))
            else:
                flow.append(Paragraph(inline(txt), styles["h3"]))
            i += 1
            continue

        # Tabla (pipe). Detectar por '|' y linea separadora '---'.
        if "|" in line and i + 1 < n and re.match(r"^\s*\|?[-: |]+\|?\s*$", lines[i + 1]):
            rows = []
            def split_row(ln):
                ln = ln.strip().strip("|")
                return [c.strip() for c in ln.split("|")]
            rows.append(split_row(line))
            i += 2  # saltar header y separador
            while i < n and "|" in lines[i] and lines[i].strip():
                rows.append(split_row(lines[i]))
                i += 1
            add_table(rows)
            continue

        # Cita >
        if stripped.startswith(">"):
            buf = []
            while i < n and lines[i].strip().startswith(">"):
                buf.append(lines[i].strip().lstrip(">").strip())
                i += 1
            flow.append(Paragraph(inline(" ".join(buf)), styles["quote"]))
            continue

        # Patron que indica el inicio de un nuevo bloque (no continuacion).
        _block_start = r"^(#{1,6}\s|[-*]\s|\d+\.\s|>|```|!\[|---+$)"

        def gather_item(first_item, start_idx):
            """Une lineas de continuacion (indentadas o no) de un item de lista."""
            buf = [first_item]
            j = start_idx
            while j < n and lines[j].strip() and \
                    not re.match(_block_start, lines[j].strip()) and \
                    "|" not in lines[j]:
                buf.append(lines[j].strip())
                j += 1
            return " ".join(buf), j

        # Lista con viñetas
        if re.match(r"^[-*]\s+", stripped):
            while i < n and re.match(r"^\s*[-*]\s+", lines[i]):
                item = re.sub(r"^\s*[-*]\s+", "", lines[i])
                item, i = gather_item(item, i + 1)
                flow.append(Paragraph("&bull;&nbsp;&nbsp;" + inline(item),
                                      styles["bullet"]))
            flow.append(Spacer(1, 3))
            continue

        # Lista numerada
        if re.match(r"^\d+\.\s+", stripped):
            while i < n and re.match(r"^\s*\d+\.\s+", lines[i]):
                num = re.match(r"^\s*(\d+)\.", lines[i]).group(1)
                item = re.sub(r"^\s*\d+\.\s+", "", lines[i])
                item, i = gather_item(item, i + 1)
                flow.append(Paragraph(f"{num}.&nbsp;&nbsp;" + inline(item),
                                      styles["bullet"]))
            flow.append(Spacer(1, 3))
            continue

        # Pie de figura (empieza con **Figura)
        if stripped.startswith("**Figura") or stripped.startswith("**Tabla"):
            buf = [stripped]
            i += 1
            while i < n and lines[i].strip() and not lines[i].strip().startswith("#") \
                    and "|" not in lines[i] and not lines[i].strip().startswith("!["):
                buf.append(lines[i].strip())
                i += 1
            flow.append(Paragraph(inline(" ".join(buf)), styles["caption"]))
            continue

        # Parrafo normal (une lineas hasta blanco)
        buf = [stripped]
        i += 1
        while i < n and lines[i].strip() and not re.match(
                r"^(#{1,6}\s|[-*]\s|\d+\.\s|>|```|!\[|---+$)", lines[i].strip()) \
                and "|" not in lines[i]:
            buf.append(lines[i].strip())
            i += 1
        # Subtitulo del encabezado (las primeras lineas en cursiva/bold centradas)
        para = " ".join(buf)
        if para.startswith("**Workshop") or para.startswith("*Documento"):
            flow.append(Paragraph(inline(para), styles["subtitle"]))
        else:
            flow.append(Paragraph(inline(para), styles["body"]))

    return flow


def main():
    with open(MD_PATH, encoding="utf-8") as fh:
        md_text = fh.read()
    styles = build_styles()
    flow = parse(md_text, styles)

    doc = SimpleDocTemplate(
        PDF_PATH, pagesize=A4,
        leftMargin=2 * cm, rightMargin=2 * cm,
        topMargin=1.8 * cm, bottomMargin=1.8 * cm,
        title="Kuramoto heterogeneo de murcielagos",
        author="Workshop de Modelado y Simulacion",
    )
    doc.build(flow)
    print(f"PDF generado: {PDF_PATH}")


if __name__ == "__main__":
    main()
