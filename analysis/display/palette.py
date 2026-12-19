# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The colour and the marker shape a coordinate frame has in every drawing.

A frame that is blue in one drawing and orange in the next asks the
reader to learn the key again, and a reader who does not will read one
frame's result as another's. So the encoding is held once, here, and
every drawing script reads it from here: one colour and one shape for
the bound frame, one for the free, one for the predicted.

More than one palette is held and a drawing is made in the one named.
Which one is used when none is named was settled by measurement and not
by eye, and the measurement is kept beside the choice: how far apart the
three colours of each palette stand as drawn, as a published simulation
renders the two red-green forms of colour-vision deficiency, and in
greyscale. Every record a drawing writes carries those figures and the
reason they decided it, so that the question of why these colours has
its answer wherever a drawing is.

Nothing here says how far apart is far enough. The palettes are printed
side by side and each is the other's scale.

The page is held here for the same reason the colours are. Every drawing
is written at the width of a full page and at the size it is printed at,
with one floor under its lettering, so the width, the lettering sizes,
the part letters and the way a file is saved are read from here and a
drawing cannot drift from its neighbours in any of them.

Three colours that are not a frame's are held here as well: the ones a
drawing of a complex gives the antigen, the antibody and the labelled
residues. They are the same in every palette, and the record of a drawing
that uses them states how far the strongest of them stands from each
frame's colour.
"""

#: The frames, in the order a drawing lists them.
FRAMES = ("bound", "free", "predicted")
FRAME_NAME = {"bound": "bound", "free": "antibody-free",
              "predicted": "predicted"}
#: The same three on the docking benchmark, whose partners are not
#: antibodies and whose own word for the second frame is unbound.
BENCHMARK_NAME = {"bound": "bound", "free": "unbound",
                  "predicted": "predicted"}
#: One shape for each frame, and the same in every palette, so that a
#: palette cannot change what tells the series apart without colour.
FRAME_MARKER = {"bound": "o", "free": "s", "predicted": "^"}
INK = "black"

#: The width a drawing is saved at, in millimetres. The journal sets
#: this ceiling, and a drawing is written at its printed size, so a
#: size in points here is a size in points on the page.
WIDTH_MM = 180.0
MM = 25.4
#: The journal asks for 5 to 7 points on the text that labels a
#: drawing. Nothing falls below the floor, and nothing but the panel
#: letter, which is not labelling, rises above 7.
SMALLEST_PT = 7.0
BODY_PT, TICK_PT, LETTER_PT = 7.0, 7.0, 9.0
DPI = 600

#: What the parts of a complex are drawn in: a quiet surface, a line
#: that is not the surface's colour, and one strong colour for the
#: labelled residues. The strong one is the reddish purple of the Okabe
#: and Ito set, which none of the frames takes in either palette. A
#: colour means one thing in a drawing, so the labelled residues cannot
#: take a colour a reader could read as a frame's, and how far this one
#: stands from each frame's is measured and written into the record.
#: The entries of the same set that no frame takes and the labelled
#: residues were not given, held so that the record can show what each
#: of them would have stood at. Black is among them and is the ink.
REST_OF_SET = {"black": "#000000", "sky blue": "#56B4E9",
               "yellow": "#F0E442", "vermilion": "#D55E00"}
#: The distance asked of a colour that has to be told from a frame's
#: inside one part of a drawing, as drawn and under the two renderings
#: of red-green deficiency. Greyscale is not among the conditions it
#: is asked under.
ASKED = 25.0
ASKED_UNDER = ("as drawn", "protan", "deutan")
ROLES = ("antigen", "antibody", "epitope")
ROLE_NAME = {"antigen": "antigen", "antibody": "antibody",
             "epitope": "epitope"}
ROLE_COLOUR = {"antigen": "#DADADA", "antibody": "#6E6E6E",
               "epitope": "#CC79A7"}

#: The three greys a drawing uses for what is not data: a band behind
#: the marks that carries a range, the hairline that closes it, and the
#: text of a note. They are greys and not colours, because a colour in
#: these drawings names a frame and nothing else, and they are kept
#: here so that one drawing cannot quietly use a grey of its own.
BAND = "#DBDBDB"
BAND_EDGE = "#9A9A9A"
NOTE_INK = "#4D4D4D"

#: The palettes, by name. The first is three entries of the Color
#: Universal Design set of Okabe and Ito: blue, orange and bluish green,
#: which that set's own guidance pairs when a reader may be unable to
#: separate red from green. The second is three light hues, kept as the
#: alternative the first was measured against.
PALETTES = {
    "okabe-ito": {"bound": "#0072B2", "free": "#E69F00",
                  "predicted": "#009E73"},
    "light": {"bound": "#0CCEFC", "free": "#B29DD9",
              "predicted": "#FCB08D"},
}
#: The palette a drawing is made in when none is named.
DEFAULT_PALETTE = "okabe-ito"
PALETTE_NOTE = {
    "okabe-ito": (
        "Three entries of the Color Universal Design set of Okabe and "
        "Ito, a published palette whose entries are chosen to stay "
        "distinguishable under the common forms of colour-vision "
        "deficiency. Blue, orange and bluish green are the three that "
        "set's own guidance pairs when red against green cannot be "
        "relied on. They were not sampled from any published drawing."),
    "light": (
        "Three light hues, held as the values they were given as. They "
        "are kept as the alternative the other palette was measured "
        "against, and a drawing is made in them only when they are "
        "named."),
}

#: Linear sRGB to the tristimulus values of the sRGB definition, and
#: the daylight white those values are scaled by on the way to CIELAB.
TO_XYZ = ((0.4124564, 0.3575761, 0.1804375),
          (0.2126729, 0.7151522, 0.0721750),
          (0.0193339, 0.1191920, 0.9503041))
WHITE_POINT = (0.95047, 1.0, 1.08883)
#: Linear RGB to cone responses, and the response a dichromat lacks
#: rebuilt from the two that remain, as Vienot, Brettel and Mollon set
#: them for their simulation of the two red-green forms. The constants
#: are checked rather than trusted: the construction leaves white and
#: blue where they are, and a test holds this copy of it to that.
TO_CONES = ((17.8824, 43.5161, 4.11935),
            (3.45565, 27.1554, 3.86714),
            (0.0299566, 0.184309, 1.46709))
REBUILT = {"protan": (0, (0.0, 2.02344, -2.52581)),
           "deutan": (1, (0.494207, 0.0, 1.24827))}
#: The conditions a palette is looked at under, in the order printed.
CONDITIONS = ("as drawn", "protan", "deutan", "greyscale")
OPENING = {"as drawn": "As drawn", "protan": "Under the protan rendering",
           "deutan": "Under the deutan rendering",
           "greyscale": "In greyscale"}


def stem_of(base, palette=None):
    """The name a drawing in one palette is written under.

    The palette used when none is named takes the plain name, and any
    other is written beside it under its own, so that two renderings of
    one drawing can be laid side by side and neither overwrites the
    other.
    """
    palette = DEFAULT_PALETTE if palette is None else palette
    if palette not in PALETTES:
        raise SystemExit(f"no palette is named {palette!r}; the palettes "
                         f"are " + ", ".join(sorted(PALETTES)))
    return base if palette == DEFAULT_PALETTE else f"{base}_{palette}"


def colours(palette=None):
    """The colour of each frame in one palette."""
    palette = DEFAULT_PALETTE if palette is None else palette
    stem_of("", palette)
    return dict(PALETTES[palette])


def linear(colour):
    """A hex colour as linear sRGB, each channel from nought to one."""
    raw = [int(colour[i:i + 2], 16) / 255.0 for i in (1, 3, 5)]
    return [c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4
            for c in raw]


def times(matrix, vector):
    return [sum(a * b for a, b in zip(row, vector)) for row in matrix]


def inverse(matrix):
    """The inverse of a three by three matrix, by its cofactors."""
    (a, b, c), (d, e, f), (g, h, i) = matrix
    det = a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)
    return (((e * i - f * h) / det, (c * h - b * i) / det,
             (b * f - c * e) / det),
            ((f * g - d * i) / det, (a * i - c * g) / det,
             (c * d - a * f) / det),
            ((d * h - e * g) / det, (b * g - a * h) / det,
             (a * e - b * d) / det))


FROM_CONES = inverse(TO_CONES)


def luminance(colour):
    """Relative luminance of a hex colour, on the sRGB definition."""
    return times(TO_XYZ, linear(colour))[1]


def seen(rgb, condition):
    """A linear colour as it stands under one viewing condition.

    Greyscale keeps the luminance and nothing else. The two red-green
    forms replace the missing cone response with the one the simulation
    rebuilds from the other two, and bring the result back to linear
    RGB, held inside the range a display can show.
    """
    if condition == "as drawn":
        return list(rgb)
    if condition == "greyscale":
        grey = times(TO_XYZ, rgb)[1]
        return [grey, grey, grey]
    at, row = REBUILT[condition]
    cones = times(TO_CONES, rgb)
    cones[at] = sum(a * b for a, b in zip(row, cones))
    return [min(1.0, max(0.0, c)) for c in times(FROM_CONES, cones)]


def lab(rgb):
    """A linear sRGB colour in CIELAB."""
    scaled = [v / w for v, w in zip(times(TO_XYZ, rgb), WHITE_POINT)]
    f = [s ** (1.0 / 3.0) if s > 216.0 / 24389.0
         else (24389.0 / 27.0 * s + 16.0) / 116.0 for s in scaled]
    return (116.0 * f[1] - 16.0, 500.0 * (f[0] - f[1]),
            200.0 * (f[1] - f[2]))


def apart(one, other, condition):
    """The CIE 1976 colour difference of two hex colours, as seen."""
    a = lab(seen(linear(one), condition))
    b = lab(seen(linear(other), condition))
    return sum((x - y) ** 2 for x, y in zip(a, b)) ** 0.5


def separation(palette):
    """Every pair of a palette's series, under every condition.

    Returns {condition: {(series, series): difference}}. Nothing here
    says how large a difference has to be: the figures of the palettes
    are printed side by side and compared with each other.
    """
    colour = PALETTES[palette]
    pairs = [(a, b) for i, a in enumerate(FRAMES) for b in FRAMES[i + 1:]]
    return {condition: {(a, b): apart(colour[a], colour[b], condition)
                        for a, b in pairs}
            for condition in CONDITIONS}


def on_the_page(colour):
    """Luminance contrast of a colour against white paper, as a ratio."""
    return 1.05 / (luminance(colour) + 0.05)


def closest(palette, condition):
    """The pair of a palette that stands nearest, and how near."""
    row = separation(palette)[condition]
    pair = min(row, key=row.get)
    return pair, row[pair]


def compared(palette):
    """One palette read against the others, a sentence per condition.

    Every sentence is formed from the measured distances, so a palette
    whose values change is described as it then stands and not as it
    stood when this was written.
    """
    out = []
    for other in sorted(n for n in PALETTES if n != palette):
        nearer = []
        for condition in CONDITIONS:
            (a, b), here = closest(palette, condition)
            (c, d), there = closest(other, condition)
            side = "nearer" if here < there else "further apart"
            if here < there:
                nearer.append(condition)
            out.append(
                f"{OPENING[condition]}, the closest pair of this palette "
                f"is {a} and {b}, at {here:.1f}; the closest pair of "
                f"\"{other}\" is {c} and {d}, at {there:.1f}. This "
                f"palette's closest pair is the {side} of the two.")
        if nearer:
            out.append(
                f"So against \"{other}\" the colours of this palette "
                f"separate the series less well in "
                f"{len(nearer)} of the {len(CONDITIONS)} conditions "
                f"looked at ({', '.join(nearer)}). Where they close up, "
                f"the marker shape is what tells the series apart, and "
                f"it does so in every condition.")
        else:
            out.append(
                f"So against \"{other}\" the colours of this palette "
                f"separate the series at least as well in every "
                f"condition looked at, and the marker shape separates "
                f"them besides.")
    return out


def decided():
    """Why the drawings are in the palette they are in, with the figures.

    The drawing was first settled in the light hues and then moved, and
    this is the record of what moved it. The two figures that did are
    quoted from the measurement, beside the same pair in the palette
    that took its place, so the reason can be checked against the table
    it was read from and does not rest on anyone's recollection of it.
    """
    kept, left = DEFAULT_PALETTE, "light"
    was, now = separation(left), separation(kept)
    central, greys = ("bound", "free"), ("bound", "predicted")
    return (
        f"A drawing is made in \"{kept}\" unless another palette is "
        f"named. That was not the first decision. The drawing was first "
        f"settled in \"{left}\", this measurement was then taken, and "
        f"the measurement reversed it. The figures in the tables below "
        f"are the ones that were read; none was changed to fit the "
        f"choice.",
        f"Two of them decided it. First, bound against free is the "
        f"contrast the drawings exist to show, and under the two "
        f"red-green renderings that pair of \"{left}\" closes to "
        f"{was['protan'][central]:.1f} and {was['deutan'][central]:.1f}, "
        f"from {was['as drawn'][central]:.1f} as drawn. The same pair of "
        f"\"{kept}\" stands at {now['protan'][central]:.1f} and "
        f"{now['deutan'][central]:.1f}.",
        f"Second, in greyscale the bound and the predicted series of "
        f"\"{left}\" stand at {was['greyscale'][greys]:.1f}, which is "
        f"one grey. The same pair of \"{kept}\" stands at "
        f"{now['greyscale'][greys]:.1f}.",
        "The marker shapes tell the series apart in both cases, and "
        "that was the ground for keeping the light hues at first. It "
        "was not enough: where the colours fail, they fail on the very "
        "comparison a reader comes to the drawing for, and a shape "
        "three points across carries less than a colour does at a "
        "glance.",
    )


def wrap(text, indent="  ", width=74):
    out, line = [], indent
    for word in str(text).split():
        if line.strip() and len(line) + len(word) + 1 > width:
            out.append(line.rstrip())
            line = indent
        line += word + " "
    if line.strip():
        out.append(line.rstrip())
    return out


def section(palette=None):
    """The part of a drawing's record that is about its colours.

    Every drawing writes this same section, so the figures and the
    reason stand beside each of them and not beside one.
    """
    palette = DEFAULT_PALETTE if palette is None else palette
    stem_of("", palette)
    out = []

    def add(text=""):
        out.append(text)

    def para(text):
        out.extend(wrap(text))
        add()

    def bullet(text):
        body = wrap(text, indent="    ")
        body[0] = "  - " + body[0].strip()
        out.extend(body)
        add()

    add("The colours and the marker shapes")
    add("-" * 74)
    add()
    para(f"This drawing is in the palette named \"{palette}\". "
         f"{PALETTE_NOTE[palette]}")
    add("  series       colour    luminance   against white   marker")
    for frame in FRAMES:
        colour = PALETTES[palette][frame]
        add(f"  {frame:<12} {colour}   "
            f"{luminance(colour):.3f}       {on_the_page(colour):>5.2f}"
            f"           {FRAME_MARKER[frame]}")
    add()
    para("Every drawing of this work gives a frame the same colour and "
         "the same shape. They are held in one place, `palette.py`, and "
         "each drawing script reads them from there.")
    add("  Why this palette")
    add()
    for text in decided():
        para(text)
    add("  How far apart the series stand")
    add()
    para("The marker shape is the same in every palette: a circle, a "
         "square and a triangle are told apart with no colour at all. So "
         "what follows measures how much the colours add to that, not "
         "whether the series can be told apart.")
    para("The distance between two colours is the CIE 1976 colour "
         "difference in CIELAB, a larger figure being further apart. It "
         "is taken four times: as drawn; as the simulation of Vienot, "
         "Brettel and Mollon renders the colours for the two red-green "
         "forms of colour-vision deficiency; and in greyscale, where "
         "only luminance is left. No figure is set here for how far "
         "apart is far enough. The palettes are printed side by side, "
         "and each is the other's scale.")
    for which in sorted(PALETTES, key=lambda n: n != palette):
        mark = "  (this drawing)" if which == palette else ""
        add(f"  {which}{mark}")
        add("    condition     bound-free   bound-predicted   "
            "free-predicted   closest")
        table_of = separation(which)
        for condition in CONDITIONS:
            row = table_of[condition]
            add(f"    {condition:<12}"
                f"{row[('bound', 'free')]:>11.1f}"
                f"{row[('bound', 'predicted')]:>18.1f}"
                f"{row[('free', 'predicted')]:>17.1f}"
                f"{min(row.values()):>10.1f}")
        add()
    for text in compared(palette):
        bullet(text)
    para("Against white paper, the last column but one of the first "
         "table is the luminance contrast of each colour with the page, "
         "as a ratio. A light colour stands closer to the page than a "
         "dark one, and a thin interval bar in it is fainter than its "
         "marker.")
    return out


def style():
    """The settings every drawing is made under.

    A symbol set between dollars is laid out by the mathematics engine,
    which keeps a typeface of its own and would otherwise set that one
    symbol in a face the rest of the drawing does not use. The face is
    therefore handed to it as well, under the name this environment
    resolves for the lettering, so that a rank correlation's rho is the
    same face as the words beside it. Where a machine carries no such
    face, both fall back together, which is the point.
    """
    face_name = face()
    return {
        "font.size": BODY_PT, "axes.labelsize": BODY_PT,
        "xtick.labelsize": TICK_PT, "ytick.labelsize": TICK_PT,
        "axes.edgecolor": INK, "axes.labelcolor": INK,
        "xtick.color": INK, "ytick.color": INK, "text.color": INK,
        "axes.linewidth": 0.6, "xtick.major.width": 0.6,
        "ytick.major.width": 0.6, "xtick.major.size": 2.2,
        "ytick.major.size": 2.2, "axes.spines.top": False,
        "axes.spines.right": False, "pdf.fonttype": 42,
        "ps.fonttype": 42, "savefig.transparent": False,
        "mathtext.fontset": "custom", "mathtext.rm": face_name,
        "mathtext.it": f"{face_name}:italic",
        "mathtext.bf": f"{face_name}:bold",
    }


def face():
    """The typeface the lettering is set in, as this environment finds it.

    A record that names the face has to name the one used, and which one
    that is depends on what the machine carries, so it is asked for and
    not written down.
    """
    from matplotlib import font_manager, rcParams
    wanted = font_manager.FontProperties(family=rcParams["font.family"])
    found = font_manager.findfont(wanted)
    return font_manager.FontProperties(fname=found).get_name()


def lettering():
    """What a record says of the typeface, the same in every drawing."""
    return (f"The lettering is {face()}, which is what this environment "
            f"sets a drawing in. A production setting may want a "
            f"different face; the size floor above is what matters for "
            f"reading and is met whatever the face.")


def page(height_mm):
    """The size of a drawing in inches: a full page across, this high."""
    return (WIDTH_MM / MM, height_mm / MM)


def letter(ax, mark, x=-0.01, y=1.0):
    """A part's letter, outside its frame at the upper left."""
    ax.text(x, y, mark, transform=ax.transAxes, fontsize=LETTER_PT,
            fontweight="bold", color=INK, ha="right", va="bottom")


def save(fig, path, metadata_of):
    """Write a drawing with its author in it and no clock.

    `metadata_of` is the function that says what a written file of this
    work carries, given its path. The portable document format would add
    the moment of writing by itself, and is told not to. The raster
    writer would name itself and its own version, which belongs in a
    drawing no more than the clock does: it would tie the bytes of a
    figure to whichever version happened to draw it, so that the same
    checkout differs in a header while every pixel agrees.
    """
    extra = dict(metadata_of(path))
    if str(path).lower().endswith(".pdf"):
        extra["CreationDate"] = None
    else:
        extra["Software"] = None
    fig.savefig(path, dpi=DPI, metadata=extra)
    return path


def sizes(height_mm):
    """The part of a drawing's record that is about its size."""
    out = ["Sizes", "-" * 74, "",
           f"  width                 {WIDTH_MM:.0f} mm, a full page across",
           f"  height                {height_mm:.0f} mm",
           f"  smallest lettering    {SMALLEST_PT:.0f} pt",
           f"  body lettering        {BODY_PT:.1f} pt",
           f"  part letters          {LETTER_PT:.0f} pt, bold",
           f"  raster resolution     {DPI} dots per inch",
           ""]
    out.extend(wrap(
        "The drawing is written at the size it is meant to be printed "
        "at, so a size in points here is a size in points on the page "
        "and nothing is scaled afterwards. A reader who scales it down "
        "breaks the floor on the lettering."))
    out.append("")
    return out


def roles():
    """The part of a record about the colours that are not a frame's.

    How far the strongest of them stands from each frame's colour is
    measured the way the frames are measured against each other, in
    both palettes, so that a reader can see it is not a frame's colour
    under any of the four conditions.
    """
    out = ["The colours of the complex", "-" * 74, ""]
    out.extend(wrap(
        "The drawing of the complex uses three colours that belong to "
        "no frame, and they are the same in every palette."))
    out.append("")
    out.append("  part               colour    luminance   against white")
    for role in ROLES:
        colour = ROLE_COLOUR[role]
        out.append(f"  {ROLE_NAME[role]:<18} {colour}   "
                   f"{luminance(colour):.3f}       "
                   f"{on_the_page(colour):>5.2f}")
    out.append("")
    out.extend(wrap(
        "The colour of the labelled residues is the one a reader could "
        "take for a frame's, so its distance from each frame's colour "
        "is given, in the same measure and under the same four "
        "conditions as the frames among themselves."))
    out.append("")
    for which in PALETTES:
        out.append(f"  {which}")
        out.append("    condition          bound        free   predicted"
                   "   closest")
        table_of = role_separation(which)
        for condition in CONDITIONS:
            row = table_of[condition]
            out.append(f"    {condition:<12}" + "".join(
                f"{row[frame]:>12.1f}" for frame in FRAMES)
                + f"{min(row.values()):>10.1f}")
        out.append("")
    out.extend(why_this_colour())
    return out


def nearest(colour, palette):
    """The closest frame colour to a colour, under each asked condition."""
    return {condition: min(apart(colour, PALETTES[palette][frame],
                                 condition) for frame in FRAMES)
            for condition in ASKED_UNDER}


def why_this_colour():
    """Why the labelled residues are the colour they are, with figures.

    Every figure in it is taken here from the colours themselves, the
    alternative's included, so the reason cannot drift from the
    measurement it rests on.
    """
    out = []

    def para(text):
        out.extend(wrap(text))
        out.append("")

    strong = ROLE_COLOUR["epitope"]
    other = REST_OF_SET["vermilion"]
    here = nearest(strong, DEFAULT_PALETTE)
    there = nearest(other, DEFAULT_PALETTE)
    hard = [c for c in ASKED_UNDER if c != "as drawn"]
    out.append("  Why this colour")
    out.append("")
    para(f"A distance of {ASKED:.0f} is what is asked of series that "
         f"have to be told apart inside one part of a drawing, as drawn "
         f"and under the two renderings of red-green deficiency. This "
         f"colour does not keep it from every frame's colour under "
         f"those renderings, as the tables above show, and it is used "
         f"all the same, for the reason that follows.")
    para("The colour of the labelled residues and the colours of the "
         "frames never stand in one part. The part that draws the "
         "complex holds no frame's colour, and the part that draws the "
         "frames marks the labelled positions in the ink of the "
         "lettering. Each of the two parts carries a key of its own and "
         "explains itself. So the distance that bears on a reader is "
         "the one across parts, as drawn.")
    para(f"The alternative was the vermilion of the same set. In the "
         f"palette named \"{DEFAULT_PALETTE}\", as drawn, vermilion "
         f"stands {there['as drawn']:.1f} from the nearest frame's "
         f"colour and this colour {here['as drawn']:.1f}. That is the "
         f"whole of the gain. Under the two renderings the worst case "
         f"is all but unchanged, "
         f"{min(there[c] for c in hard):.1f} for vermilion and "
         f"{min(here[c] for c in hard):.1f} for this colour, and "
         f"nothing here says the colour is easier to tell from a "
         f"frame's under either deficiency.")
    para("What the other entries of the set that no frame takes would "
         "have stood at, nearest frame colour under each condition:")
    for which in PALETTES:
        out.append(f"  {which}")
        out.append("    entry             as drawn      protan      deutan"
                   "   closest")
        rows = dict(REST_OF_SET)
        rows["reddish purple (used)"] = strong
        for name, colour in rows.items():
            got = nearest(colour, which)
            out.append(f"    {name:<22}" + "".join(
                f"{got[c]:>7.1f}     " for c in ASKED_UNDER).rstrip()
                + f"{min(got.values()):>10.1f}")
        out.append("")
    kept = {name: [w for w in PALETTES
                   if min(nearest(colour, w).values()) >= ASKED]
            for name, colour in REST_OF_SET.items()}
    out.append(f"  which of them keep {ASKED:.0f} under all three "
               f"conditions")
    for name, where in kept.items():
        said = ("neither palette" if not where else
                "both palettes" if len(where) == len(PALETTES) else
                f"{where[0]} only")
        out.append(f"    {name:<12}{said}")
    out.append("")
    para("Black is the ink of the lettering and of the marks on the "
         "frames, so it cannot also be the labelled residues. Where "
         "another entry keeps the distance under all three conditions, "
         "its distance as drawn is in the table beside the one this "
         "colour stands at, which is the distance that bears on a "
         "reader here.")
    return out


def role_separation(palette):
    """How far the labelled residues' colour stands from each frame's."""
    strong = ROLE_COLOUR["epitope"]
    return {condition: {frame: apart(strong, PALETTES[palette][frame],
                                     condition) for frame in FRAMES}
            for condition in CONDITIONS}
