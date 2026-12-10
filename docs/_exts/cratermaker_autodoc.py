import re

from docutils.nodes import fully_normalize_name

_FOOTNOTE_DEF_RE = re.compile(r"^(\s*)\.\.\s+\[#([A-Za-z0-9_.:+-]+)\]\s+")


def reset_page_footnotes(app, docname, source):
    """Track named footnote definitions already present on each Sphinx document so autodoc never emits duplicates."""
    seen = getattr(app.env, "_cm_seen_footnotes", None)
    if seen is None:
        seen = {}
        app.env._cm_seen_footnotes = seen
    doc_seen = set()
    if source:
        for m in _FOOTNOTE_DEF_RE.finditer(source[0]):
            doc_seen.add(fully_normalize_name(m.group(2)))
    seen[docname] = doc_seen


def deduplicate_docstring_footnotes(app, what, name, obj, options, lines):
    """Deduplicate repeated ``.. [#key]`` definitions across multiple autodoc members rendered on the same page."""
    docname = getattr(app.env, "docname", None)
    if not docname or not lines:
        return
    seen = getattr(app.env, "_cm_seen_footnotes", None)
    if seen is None:
        seen = {}
        app.env._cm_seen_footnotes = seen
    doc_seen = seen.setdefault(docname, set())

    out = []
    i = 0
    n = len(lines)
    removed_any = False
    while i < n:
        m = _FOOTNOTE_DEF_RE.match(lines[i])
        if m:
            base_indent = len(m.group(1))
            norm_key = fully_normalize_name(m.group(2))
            j = i + 1
            while j < n:
                stripped = lines[j].strip()
                if stripped == "":
                    # Peek ahead: only include blank line if followed by an indented continuation line
                    k = j + 1
                    while k < n and lines[k].strip() == "":
                        k += 1
                    if k < n and (len(lines[k]) - len(lines[k].lstrip())) > base_indent and not _FOOTNOTE_DEF_RE.match(lines[k]):
                        j = k + 1
                        continue
                    break
                if (len(lines[j]) - len(lines[j].lstrip())) > base_indent and not _FOOTNOTE_DEF_RE.match(lines[j]):
                    j += 1
                else:
                    break
            if norm_key in doc_seen:
                removed_any = True
            else:
                doc_seen.add(norm_key)
                out.extend(lines[i:j])
            i = j
            continue
        out.append(lines[i])
        i += 1

    if removed_any:
        # Strip any `.. rubric:: References` section left empty after deduplicating all of its footnotes
        cleaned = []
        idx = 0
        m_len = len(out)
        while idx < m_len:
            if out[idx].strip() == ".. rubric:: References":
                look = idx + 1
                while look < m_len and out[look].strip() == "":
                    look += 1
                if look >= m_len or out[look].strip().startswith(".. rubric::"):
                    idx = look
                    continue
            cleaned.append(out[idx])
            idx += 1
        lines[:] = cleaned
    else:
        lines[:] = out


def process_component_docstring(app, what, name, obj, options, lines):
    from cratermaker.components.counting import Counting
    from cratermaker.components.morphology import Morphology
    from cratermaker.components.production import Production
    from cratermaker.components.projectile import Projectile
    from cratermaker.components.scaling import Scaling
    from cratermaker.components.subsurface import Subsurface
    from cratermaker.components.surface import Surface
    from cratermaker.components.target import Target

    component_classes = {
        "Scaling": Scaling,
        "Production": Production,
        "Morphology": Morphology,
        "Surface": Surface,
        "Projectile": Projectile,
        "Target": Target,
        "Counting": Counting,
        "Subsurface": Subsurface,
    }

    if name.endswith(".maker"):
        parent_name = name.rsplit(".", 1)[0]
        cls_name = parent_name.split(".")[-1].capitalize()
        cls = component_classes.get(cls_name)
        if cls and hasattr(cls, "available"):
            try:
                available = cls.available()
                if available:
                    lines.append("")
                    lines.append("**Available models:**")
                    lines.append("")
                    for item in available:
                        lines.append(f"- ``{item}``")
            except Exception as e:
                lines.append("")
                lines.append(f"*Error listing available components: {e}*")


def strip_private_mixins(app, name, obj, options, bases):
    """Hide internal ``_``-prefixed mixin classes from rendered inheritance lists."""
    bases[:] = [b for b in bases if not getattr(b, "__name__", "").startswith("_")]


def setup(app):
    app.connect("source-read", reset_page_footnotes)
    app.connect("autodoc-process-docstring", process_component_docstring)
    app.connect("autodoc-process-docstring", deduplicate_docstring_footnotes, priority=600)
    app.connect("autodoc-process-bases", strip_private_mixins)
