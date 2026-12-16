def add_math(paragraph, tex, size=11):
    tex = tex.replace('\\\\prime', "'").replace('\\prime', "'")
    tex = tex.replace('\\longrightarrow', '\\to').replace('\\sim', '∼').replace('_*', '_e')
    mml = latex2mathml.converter.convert(tex)
    xml = mathml2omml.convert(mml)
    if 'xmlns:m=' not in xml:
        xml = xml.replace('<m:oMath', '<m:oMath xmlns:m="' + MATH_NS + '"', 1)
    try:
        node = etree.fromstring(xml.encode('utf-8'))
    except etree.XMLSyntaxError as error:
        raise RuntimeError('Native equation conversion failed: ' + tex) from error
    for rad in node.iter('{' + MATH_NS + '}rad'):
        if rad.find('{' + MATH_NS + '}radPr') is None:
            props = OxmlElement('m:radPr')
            hide = OxmlElement('m:degHide')
            hide.set(qn('m:val'), '1')
            props.append(hide)
            rad.insert(0, props)
        if rad.find('{' + MATH_NS + '}deg') is None:
            rad.insert(1, OxmlElement('m:deg'))
    for nary in node.iter('{' + MATH_NS + '}nary'):
        props = nary.find('{' + MATH_NS + '}naryPr')
        for part in ['sub', 'sup']:
            arg = nary.find('{' + MATH_NS + '}' + part)
            if arg is None or not ''.join(arg.itertext()).strip():
                hide = OxmlElement('m:' + part + 'Hide')
                hide.set(qn('m:val'), '1')
                props.append(hide)
    for mr in node.iter('{' + MATH_NS + '}r'):
        text = ''.join(mr.itertext())
        if text in ['∼', '→', '′', '*', '|']:
            mp = mr.find('{' + MATH_NS + '}rPr')
            if mp is not None:
                sty = mp.find('{' + MATH_NS + '}sty')
                if sty is not None:
                    sty.set(qn('m:val'), 'p')
        rp = mr.find(qn('w:rPr'))
        if rp is None:
            rp = OxmlElement('w:rPr')
            mr.insert(0, rp)
        rf = OxmlElement('w:rFonts')
        rf.set(qn('w:ascii'), 'Cambria Math')
        rf.set(qn('w:hAnsi'), 'Cambria Math')
        rp.append(rf)
        sz = OxmlElement('w:sz')
        sz.set(qn('w:val'), str(int(size * 2)))
        rp.append(sz)
    paragraph._p.append(node)

def body(text, size=11):
    para = doc.add_paragraph()
    para.paragraph_format.widow_control = True
    chunks = re.split('(\\$[^$]+\\$)', text)
    for chunk in chunks:
        if chunk.startswith('$') and chunk.endswith('$'):
            add_math(para, chunk[1:-1], size)
        else:
            run = para.add_run(chunk)
            run.font.size = Pt(size)
    return para

def link(para, label, url):
    rel = para.part.relate_to(url, 'http://schemas.openxmlformats.org/officeDocument/2006/relationships/hyperlink', is_external=True)
    h = OxmlElement('w:hyperlink')
    h.set(qn('r:id'), rel)
    r = OxmlElement('w:r')
    rp = OxmlElement('w:rPr')
    color = OxmlElement('w:color')
    color.set(qn('w:val'), '174F6E')
    rp.append(color)
    sz = OxmlElement('w:sz')
    sz.set(qn('w:val'), '19')
    rp.append(sz)
    r.append(rp)
    t = OxmlElement('w:t')
    t.text = label
    r.append(t)
    h.append(r)
    para._p.append(h)
