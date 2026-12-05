"""Build the Reaction Playground decision page from decision_v2.md."""
import html
import re
import sys

sys.path.insert(0, sys.argv[1])  # pylib
from markdown_it import MarkdownIt
from mdit_py_plugins.anchors import anchors_plugin

SRC, OUT = sys.argv[2], sys.argv[3]
md_text = open(SRC, encoding="utf-8").read()

# Drop the H1 and the two italic intro paragraphs: the page header replaces them.
first_rule = md_text.index("\n---\n")
md_text = md_text[first_rule + 5:]

md_text = md_text.replace(
    "## Appendix B. Measurement scripts, data and provenance (this container)\n",
    "## Appendix B. Measurement scripts, data and provenance (this container)\n\n"
    "*Copies of the scripts, results and this page now live in the repository under `docs/reaction-playground/`.*\n",
)


def slugify(s):
    s = re.sub(r"<[^>]+>", "", s)
    s = s.lower()
    s = re.sub(r"[^\w\s-]", "", s)
    s = re.sub(r"[\s_]+", "-", s).strip("-")
    return s


md = MarkdownIt("commonmark", {"html": False, "typographer": False}).enable("table")
md.use(anchors_plugin, min_level=2, max_level=3, slug_func=slugify, permalink=False)
tokens = md.parse(md_text)

toc = []
for i, tok in enumerate(tokens):
    if tok.type == "heading_open" and tok.tag in ("h2", "h3"):
        text = tokens[i + 1].content
        text = re.sub(r"\*\*|`", "", text)
        toc.append((tok.tag, tok.attrs.get("id"), text))

body = md.renderer.render(tokens, md.options, {})

body = body.replace("<table>", '<div class="table-wrap"><table>').replace("</table>", "</table></div>")
body = body.replace("<blockquote>", '<blockquote class="decision">', 1)
body = body.replace("<blockquote>\n", '<blockquote class="box">\n')
body = re.sub(r'<a href="(https?://[^"]+)"', r'<a href="\1" target="_blank" rel="noopener"', body)

# Table of contents: h2 with nested h3
toc_html = ['<ol class="toc-list">']
open_sub = False
for tag, hid, text in toc:
    t = html.escape(text)
    if tag == "h2":
        if open_sub:
            toc_html.append("</ol></li>")
            open_sub = False
        else:
            if len(toc_html) > 1:
                toc_html.append("</li>")
        toc_html.append(f'<li><a href="#{hid}">{t}</a>')
    else:
        if not open_sub:
            toc_html.append('<ol class="toc-sub">')
            open_sub = True
        toc_html.append(f'<li><a href="#{hid}">{t}</a></li>')
if open_sub:
    toc_html.append("</ol></li>")
else:
    toc_html.append("</li>")
toc_html.append("</ol>")
toc_html = "\n".join(toc_html)

shell = open(sys.argv[4], encoding="utf-8").read()
page = shell.replace("<!--TOC-->", toc_html).replace("<!--BODY-->", body)
open(OUT, "w", encoding="utf-8").write(page)
print("headings", len(toc), "bytes", len(page))
