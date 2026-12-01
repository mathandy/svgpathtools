# Note: This file was taken mostly as is from the svg.path module (v 2.0)
from __future__ import division, absolute_import, print_function
import os
import tempfile
import unittest
import warnings
from svgpathtools import Path, Line, QuadraticBezier, CubicBezier, Arc, parse_path
import svgpathtools

import numpy as np


def construct_rotation_tf(a, x, y):
    a = a * np.pi / 180.0
    tf_offset = np.identity(3)
    tf_offset[0:2, 2:3] = np.array([[x], [y]])
    tf_rotate = np.identity(3)
    tf_rotate[0:2, 0:2] = np.array([[np.cos(a), -np.sin(a)],
                                    [np.sin(a), np.cos(a)]])
    tf_offset_neg = np.identity(3)
    tf_offset_neg[0:2, 2:3] = np.array([[-x], [-y]])

    return tf_offset.dot(tf_rotate).dot(tf_offset_neg)


class TestParser(unittest.TestCase):

    def test_svg_examples(self):
        """Examples from the SVG spec"""
        path1 = parse_path('M 100 100 L 300 100 L 200 300 z')
        self.assertEqual(path1, Path(Line(100 + 100j, 300 + 100j),
                                     Line(300 + 100j, 200 + 300j),
                                     Line(200 + 300j, 100 + 100j)))
        self.assertTrue(path1.isclosed())

        # for Z command behavior when there is multiple subpaths
        path1 = parse_path('M 0 0 L 50 20 M 100 100 L 300 100 L 200 300 z')
        self.assertEqual(path1, Path(Line(0 + 0j, 50 + 20j),
                                     Line(100 + 100j, 300 + 100j),
                                     Line(300 + 100j, 200 + 300j),
                                     Line(200 + 300j, 100 + 100j)))

        path1 = parse_path('M 100 100 L 200 200')
        path2 = parse_path('M100 100L200 200')
        self.assertEqual(path1, path2)

        path1 = parse_path('M 100 200 L 200 100 L -100 -200')
        path2 = parse_path('M 100 200 L 200 100 -100 -200')
        self.assertEqual(path1, path2)

        path1 = parse_path("""M100,200 C100,100 250,100 250,200
                              S400,300 400,200""")
        self.assertEqual(path1, Path(CubicBezier(100 + 200j,
                                                 100 + 100j,
                                                 250 + 100j,
                                                 250 + 200j),
                                     CubicBezier(250 + 200j,
                                                 250 + 300j,
                                                 400 + 300j,
                                                 400 + 200j)))

        path1 = parse_path('M100,200 C100,100 400,100 400,200')
        self.assertEqual(path1, Path(CubicBezier(100 + 200j,
                                                 100 + 100j,
                                                 400 + 100j,
                                                 400 + 200j)))

        path1 = parse_path('M100,500 C25,400 475,400 400,500')
        self.assertEqual(path1, Path(CubicBezier(100 + 500j,
                                                 25 + 400j,
                                                 475 + 400j,
                                                 400 + 500j)))

        path1 = parse_path('M100,800 C175,700 325,700 400,800')
        self.assertEqual(path1, Path(CubicBezier(100 + 800j,
                                                 175 + 700j,
                                                 325 + 700j,
                                                 400 + 800j)))

        path1 = parse_path('M600,200 C675,100 975,100 900,200')
        self.assertEqual(path1, Path(CubicBezier(600 + 200j,
                                                 675 + 100j,
                                                 975 + 100j,
                                                 900 + 200j)))

        path1 = parse_path('M600,500 C600,350 900,650 900,500')
        self.assertEqual(path1, Path(CubicBezier(600 + 500j,
                                                 600 + 350j,
                                                 900 + 650j,
                                                 900 + 500j)))

        path1 = parse_path("""M600,800 C625,700 725,700 750,800
                              S875,900 900,800""")
        self.assertEqual(path1, Path(CubicBezier(600 + 800j,
                                                 625 + 700j,
                                                 725 + 700j,
                                                 750 + 800j),
                                     CubicBezier(750 + 800j,
                                                 775 + 900j,
                                                 875 + 900j,
                                                 900 + 800j)))

        path1 = parse_path('M200,300 Q400,50 600,300 T1000,300')
        self.assertEqual(path1, Path(QuadraticBezier(200 + 300j,
                                                     400 + 50j,
                                                     600 + 300j),
                                     QuadraticBezier(600 + 300j,
                                                     800 + 550j,
                                                     1000 + 300j)))

        path1 = parse_path('M300,200 h-150 a150,150 0 1,0 150,-150 z')
        self.assertEqual(path1, Path(Line(300 + 200j, 150 + 200j),
                                Arc(150 + 200j, 150 + 150j, 0, 1, 0, 300 + 50j),
                                Line(300 + 50j, 300 + 200j)))

        path1 = parse_path('M275,175 v-150 a150,150 0 0,0 -150,150 z')
        self.assertEqual(path1,
                         Path(Line(275 + 175j, 275 + 25j),
                              Arc(275 + 25j, 150 + 150j, 0, 0, 0, 125 + 175j),
                              Line(125 + 175j, 275 + 175j)))

        path1 = parse_path("""M600,350 l 50,-25
                              a25,25 -30 0,1 50,-25 l 50,-25
                              a25,50 -30 0,1 50,-25 l 50,-25
                              a25,75 -30 0,1 50,-25 l 50,-25
                              a25,100 -30 0,1 50,-25 l 50,-25""")
        self.assertEqual(path1,
                         Path(Line(600 + 350j, 650 + 325j),
                              Arc(650 + 325j, 25 + 25j, -30, 0, 1, 700 + 300j),
                              Line(700 + 300j, 750 + 275j),
                              Arc(750 + 275j, 25 + 50j, -30, 0, 1, 800 + 250j),
                              Line(800 + 250j, 850 + 225j),
                              Arc(850 + 225j, 25 + 75j, -30, 0, 1, 900 + 200j),
                              Line(900 + 200j, 950 + 175j),
                              Arc(950 + 175j, 25 + 100j, -30, 0, 1, 1000 + 150j),
                              Line(1000 + 150j, 1050 + 125j)))

    def test_others(self):
        # Other paths that need testing:

        # Relative moveto:
        path1 = parse_path('M 0 0 L 50 20 m 50 80 L 300 100 L 200 300 z')
        self.assertEqual(path1, Path(Line(0 + 0j, 50 + 20j),
                                     Line(100 + 100j, 300 + 100j),
                                     Line(300 + 100j, 200 + 300j),
                                     Line(200 + 300j, 100 + 100j)))

        # Initial smooth and relative CubicBezier
        path1 = parse_path("""M100,200 s 150,-100 150,0""")
        self.assertEqual(path1,
                         Path(CubicBezier(100 + 200j,
                                          100 + 200j,
                                          250 + 100j,
                                          250 + 200j)))

        # Initial smooth and relative QuadraticBezier
        path1 = parse_path("""M100,200 t 150,0""")
        self.assertEqual(path1,
                         Path(QuadraticBezier(100 + 200j,
                                              100 + 200j,
                                              250 + 200j)))

        # Relative QuadraticBezier
        path1 = parse_path("""M100,200 q 0,0 150,0""")
        self.assertEqual(path1,
                         Path(QuadraticBezier(100 + 200j,
                                              100 + 200j,
                                              250 + 200j)))

    def test_negative(self):
        """You don't need spaces before a minus-sign"""
        path1 = parse_path('M100,200c10-5,20-10,30-20')
        path2 = parse_path('M 100 200 c 10 -5 20 -10 30 -20')
        self.assertEqual(path1, path2)

    def test_arc_flag_packing(self):
        """Arc flags may run straight into the next number (#129)."""
        # Each packed form must parse identically to the spaced-out form.
        equivalent = [
            ('M 0 0 A 5 5 0 0110 0', 'M 0 0 A 5 5 0 0 1 10 0'),
            ('M 0 0 A 5 5 0 1110 0', 'M 0 0 A 5 5 0 1 1 10 0'),
            ('M 0 0 A 5 5 0 0010 0', 'M 0 0 A 5 5 0 0 0 10 0'),
            ('M 0 0 a 5 5 0 0010 0', 'M 0 0 a 5 5 0 0 0 10 0'),
            ('M 0 0 A 5 5 0 01-10 0', 'M 0 0 A 5 5 0 0 1 -10 0'),
            ('M 0 0 A 5 5 0 0 1 10 0 5 5 0 1120 0',
             'M 0 0 A 5 5 0 0 1 10 0 5 5 0 1 1 20 0'),
        ]
        for packed, spaced in equivalent:
            self.assertEqual(parse_path(packed), parse_path(spaced))

        # The flags carry through to the resulting Arc.
        arc = parse_path('M 0 0 A 5 5 0 0110 0')[0]
        self.assertFalse(arc.large_arc)
        self.assertTrue(arc.sweep)
        self.assertEqual(arc.end, 10 + 0j)

        # Real-world path from issue #129 (simple-icons "emlakjet") with packed
        # "00" flags; this used to raise IndexError.
        icon = 'M12 0a3.543 3.543 0 00-1.267 2.471A3.543 3.543 0 0012 0z'
        path = parse_path(icon)
        self.assertEqual(len(path), 2)
        self.assertTrue(all(isinstance(seg, Arc) for seg in path))
        self.assertFalse(path[0].large_arc)
        self.assertFalse(path[0].sweep)

    def test_arc_identical_endpoints(self):
        """Per SVG 1.1 F.6.2, an arc with identical endpoints is omitted."""
        self.assertEqual(parse_path('M 10 10 A 20 20 0 0 1 10 10'), Path())
        self.assertEqual(
            parse_path('M 10 10 a 20 20 0 0 1 0 0 L 20 20'),
            Path(Line(10 + 10j, 20 + 20j)),
        )
        self.assertEqual(
            parse_path('M 10 10 A 0 0 0 0 1 10 10 L 20 20'),
            Path(Line(10 + 10j, 20 + 20j)),
        )
        self.assertEqual(
            parse_path('M 10 10 A 20 20 0 0 1 10 10 20 20 0 0 1 30 10'),
            Path(Arc(10 + 10j, 20 + 20j, 0, 0, 1, 30 + 10j)),
        )

    def test_numbers(self):
        """Exponents and other number format cases"""
        # It can be e or E, the plus is optional, and a minimum of
        # +/-3.4e38 must be supported.
        path1 = parse_path('M-3.4e38 3.4E+38L-3.4E-38,3.4e-38')
        path2 = Path(Line(-3.4e+38 + 3.4e+38j, -3.4e-38 + 3.4e-38j))
        self.assertEqual(path1, path2)

    def test_errors(self):
        self.assertRaises(ValueError, parse_path,
                          'M 100 100 L 200 200 Z 100 200')

    def test_truncated_commands(self):
        # A command missing some of its coordinates used to pop past the end of
        # the token list and raise a bare IndexError instead of a ValueError.
        for d in ('M', 'M 10', 'M 0 0 L', 'M 0 0 C 1 1 2 2',
                  'H', 'V', 'Q 1 1', 'A 1 1 0 0 1'):
            self.assertRaises(ValueError, parse_path, d)

    def test_leading_smooth_command(self):
        # A path starting with a smooth command (S/T) has no previous control
        # point to reflect; the first control point coincides with the current
        # point. This used to raise a TypeError from ``None in 'CS'``.
        self.assertEqual(parse_path('S 1 1 2 2'),
                         Path(CubicBezier(0j, 0j, 1 + 1j, 2 + 2j)))
        self.assertEqual(parse_path('T 1 1'),
                         Path(QuadraticBezier(0j, 0j, 1 + 1j)))


    def test_transform(self):

        tf_matrix = svgpathtools.parser.parse_transform(
            'matrix(1.0 2.0 3.0 4.0 5.0 6.0)')
        expected_tf_matrix = np.identity(3)
        expected_tf_matrix[0:2, 0:3] = np.array([[1.0, 3.0, 5.0],
                                                 [2.0, 4.0, 6.0]])
        self.assertTrue(np.array_equal(expected_tf_matrix, tf_matrix))

        # Try a test with no y specified
        expected_tf_translate = np.identity(3)
        expected_tf_translate[0, 2] = -36
        self.assertTrue(np.array_equal(
            expected_tf_translate,
            svgpathtools.parser.parse_transform('translate(-36)')
        ))

        # Now specify y
        expected_tf_translate[1, 2] = 45.5
        tf_translate = svgpathtools.parser.parse_transform(
            'translate(-36 45.5)')
        self.assertTrue(np.array_equal(expected_tf_translate, tf_translate))

        # Try a test with no y specified
        expected_tf_scale = np.identity(3)
        expected_tf_scale[0, 0] = 10
        expected_tf_scale[1, 1] = 10
        self.assertTrue(np.array_equal(
            expected_tf_scale,
            svgpathtools.parser.parse_transform('scale(10)')
        ))

        # Now specify y
        expected_tf_scale[1, 1] = 0.5
        tf_scale = svgpathtools.parser.parse_transform('scale(10 0.5)')
        self.assertTrue(np.array_equal(expected_tf_scale, tf_scale))

        tf_rotation = svgpathtools.parser.parse_transform('rotate(-10 50 100)')
        expected_tf_rotation = construct_rotation_tf(-10, 50, 100)
        self.assertTrue(np.array_equal(expected_tf_rotation, tf_rotation))

        # Try a test with no offset specified
        self.assertTrue(np.array_equal(
            construct_rotation_tf(50, 0, 0),
            svgpathtools.parser.parse_transform('rotate(50)')
        ))

        expected_tf_skewx = np.identity(3)
        expected_tf_skewx[0, 1] = np.tan(40.0 * np.pi/180.0)
        tf_skewx = svgpathtools.parser.parse_transform('skewX(40)')
        self.assertTrue(np.array_equal(expected_tf_skewx, tf_skewx))

        expected_tf_skewy = np.identity(3)
        expected_tf_skewy[1, 0] = np.tan(30.0 * np.pi / 180.0)
        tf_skewy = svgpathtools.parser.parse_transform('skewY(30)')
        self.assertTrue(np.array_equal(expected_tf_skewy, tf_skewy))

        self.assertTrue(np.array_equal(
            tf_rotation.dot(tf_translate).dot(tf_skewx).dot(tf_scale),
            svgpathtools.parser.parse_transform(
                """rotate(-10 50 100)
                   translate(-36 45.5)
                   skewX(40)
                   scale(10 0.5)""")
        ))

    def test_transform_whitespace(self):
        # Values may be separated by any whitespace, not just spaces.
        expected_tf_matrix = np.identity(3)
        expected_tf_matrix[0:2, 0:3] = np.array([[1.0, 3.0, 5.0],
                                                 [2.0, 4.0, 6.0]])
        tf_matrix = svgpathtools.parser.parse_transform(
            'matrix(1, 2,\n3  4\t5 6)')
        self.assertTrue(np.array_equal(expected_tf_matrix, tf_matrix))

    def test_transform_malformed(self):
        bad_transforms = ('matrix(1 x 3 4 5 6)',       # non-numeric value
                          'translate(a)',              # non-numeric value
                          'scale()',                   # wrong number of values
                          'rotate(1 2 z)',             # non-numeric value
                          'bogus(5)',                  # unknown transform type
                          'notmatrix(1 0 0 1 0 0)',    # unknown transform type
                          'translate(nan)',            # non-finite value
                          'scale(1 inf)',              # non-finite value
                          'translate(1_0)',            # not an SVG number
                          'scale(1e999)',              # overflows to inf
                          'foo(1',                     # missing closing paren
                          'matrix',                    # no parens at all
                          'matrix(1(2)',               # extra opening paren
                          'rotate(30))')               # stray closing paren

        # By default, each invalid substring warns and contributes an
        # identity matrix.  ('rotate(30))' is excluded because its valid
        # 'rotate(30)' part still applies.)
        identity = np.identity(3)
        for bad in bad_transforms[:-1]:
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter('always')
                tf = svgpathtools.parser.parse_transform(bad)
            self.assertTrue(caught, msg=bad)
            self.assertTrue(np.array_equal(identity, tf), msg=bad)

        # Valid substrings still apply alongside skipped invalid ones.
        expected_tf_translate = np.identity(3)
        expected_tf_translate[0, 2] = 10
        expected_tf_translate[1, 2] = 20
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter('always')
            tf = svgpathtools.parser.parse_transform(
                'translate(10 20) matrix(1 x 3 4 5 6)')
        self.assertTrue(caught)
        self.assertTrue(np.array_equal(expected_tf_translate, tf))

        # With strict=True, invalid transform syntax raises a ValueError.
        for bad in bad_transforms:
            with self.assertRaises(ValueError, msg=bad):
                svgpathtools.parser.parse_transform(bad, strict=True)

        # Error messages identify the offending substring.
        with self.assertRaisesRegex(ValueError, r'rotate\(1 2'):
            svgpathtools.parser.parse_transform('rotate(1 2)', strict=True)

        # None, '' and 'none' yield identity silently, even in strict
        # mode; other non-strings raise TypeError.
        for empty in (None, '', 'none', ' none '):
            with warnings.catch_warnings():
                warnings.simplefilter('error')
                tf = svgpathtools.parser.parse_transform(empty, strict=True)
            self.assertTrue(np.array_equal(identity, tf), msg=repr(empty))
        for bad_type in (0, False, [], 0.5):
            with self.assertRaises(TypeError, msg=repr(bad_type)):
                svgpathtools.parser.parse_transform(bad_type)

    def test_transform_separators(self):
        # Transforms in a list may be separated by whitespace, commas, or
        # (leniently) nothing at all; all should parse identically, in
        # strict mode too.
        expected = svgpathtools.parser.parse_transform(
            'translate(10 20) rotate(30)', strict=True)
        for tf_str in ('translate(10 20),rotate(30)',
                       'translate(10 20) , rotate(30)',
                       'translate(10 20)\nrotate(30)',
                       'translate(10 20)rotate(30)',
                       # A trailing list-separator comma is harmless.
                       'translate(10 20),rotate(30),',
                       'translate(10 20),rotate(30) , '):
            with warnings.catch_warnings():
                warnings.simplefilter('error')
                tf = svgpathtools.parser.parse_transform(tf_str, strict=True)
            self.assertTrue(np.array_equal(expected, tf), msg=tf_str)

    def test_transform_warning_category(self):
        # Lenient-mode warnings use SVGSyntaxWarning, a UserWarning
        # subclass, so they can be filtered or escalated selectively
        # while existing UserWarning filters keep working.
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter('always')
            svgpathtools.parse_transform('translate(a)')
        self.assertTrue(caught)
        for w in caught:
            self.assertTrue(issubclass(w.category,
                                       svgpathtools.SVGSyntaxWarning))
            self.assertTrue(issubclass(w.category, UserWarning))

    def test_document_strict_transform_parsing(self):
        svg = ('<svg xmlns="http://www.w3.org/2000/svg">'
               '<path d="M 0,0 L 1,1" transform="translate(a)"/></svg>')

        # Default: lenient, warns with SVGSyntaxWarning.
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter('always')
            paths = svgpathtools.Document.from_svg_string(svg).paths()
        self.assertEqual(len(paths), 1)
        self.assertTrue(any(issubclass(w.category,
                                       svgpathtools.SVGSyntaxWarning)
                            for w in caught))

        # The warning category can be escalated to an error.
        with warnings.catch_warnings():
            warnings.simplefilter('error', svgpathtools.SVGSyntaxWarning)
            with self.assertRaises(svgpathtools.SVGSyntaxWarning):
                svgpathtools.Document.from_svg_string(svg).paths()

        # Opt-in strict parsing raises ValueError.
        doc = svgpathtools.Document.from_svg_string(
            svg, strict_transform_parsing=True)
        with self.assertRaises(ValueError):
            doc.paths()

    def test_sax_document_strict_transform_parsing(self):
        svg = ('<svg xmlns="http://www.w3.org/2000/svg">'
               '<path d="M 0,0 L 1,1" transform="translate(a)"/></svg>')
        fd, fname = tempfile.mkstemp(suffix='.svg')
        try:
            with os.fdopen(fd, 'w') as f:
                f.write(svg)

            # Default: lenient, warns with SVGSyntaxWarning.
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter('always')
                svgpathtools.SaxDocument(fname)
            self.assertTrue(any(issubclass(w.category,
                                           svgpathtools.SVGSyntaxWarning)
                                for w in caught))

            # Opt-in strict parsing raises ValueError.
            with self.assertRaises(ValueError):
                svgpathtools.SaxDocument(fname,
                                         strict_transform_parsing=True)
        finally:
            os.remove(fname)

    def test_pathd_init(self):
        path0 = Path('')
        path1 = parse_path("M 100 100 L 300 100 L 200 300 z")
        path2 = Path("M 100 100 L 300 100 L 200 300 z")
        self.assertEqual(path1, path2)

        path1 = parse_path("m 100 100 L 300 100 L 200 300 z", current_pos=50+50j)
        path2 = Path("m 100 100 L 300 100 L 200 300 z")
        self.assertNotEqual(path1, path2)

        path1 = parse_path("m 100 100 L 300 100 L 200 300 z")
        path2 = Path("m 100 100 L 300 100 L 200 300 z", current_pos=50 + 50j)
        self.assertNotEqual(path1, path2)

        path1 = parse_path("m 100 100 L 300 100 L 200 300 z", current_pos=50 + 50j)
        path2 = Path("m 100 100 L 300 100 L 200 300 z", current_pos=50 + 50j)
        self.assertEqual(path1, path2)

        path1 = parse_path("m 100 100 L 300 100 L 200 300 z", 50+50j)
        path2 = Path("m 100 100 L 300 100 L 200 300 z")
        self.assertNotEqual(path1, path2)

        path1 = parse_path("m 100 100 L 300 100 L 200 300 z")
        path2 = Path("m 100 100 L 300 100 L 200 300 z", 50 + 50j)
        self.assertNotEqual(path1, path2)

        path1 = parse_path("m 100 100 L 300 100 L 200 300 z", 50 + 50j)
        path2 = Path("m 100 100 L 300 100 L 200 300 z", 50 + 50j)
        self.assertEqual(path1, path2)

    def test_issue_99(self):
        p = Path("M  100 250    S  200 200   200 250     300 300   300 250")
        self.assertEqual(p.d(useSandT=True), 'M 100.0,250.0 S 200.0,200.0 200.0,250.0 S 300.0,300.0 300.0,250.0')
        self.assertEqual(p.d(),
                         'M 100.0,250.0 C 100.0,250.0 200.0,200.0 200.0,250.0 C 200.0,300.0 300.0,300.0 300.0,250.0')
        self.assertNotEqual(p.d(),
                         'M 100.0,250.0 C 100.0,250.0 200.0,200.0 200.0,250.0 C 200.0,250.0 300.0,300.0 300.0,250.0')
