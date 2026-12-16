import unittest

from svgpathtools import Document


class TestDocumentOrder(unittest.TestCase):
    def setUp(self):
        self.doc = Document.from_svg_string("""
            <svg xmlns="http://www.w3.org/2000/svg">
              <line id="first" x1="0" y1="0" x2="1" y2="0"/>
              <g id="layer" transform="translate(10 0)">
                <g transform="scale(2)">
                  <path id="nested" d="M1 0h1"/>
                </g>
                <path id="local" d="M1 0h1"/>
              </g>
              <path id="middle" d="M1 0h1"/>
              <g><path id="last" d="M1 0h1"/></g>
            </svg>""")

    def test_mixed_shapes_and_groups(self):
        paths = self.doc.paths()
        self.assertEqual([p.element.get('id') for p in paths],
                         ['first', 'nested', 'local', 'middle', 'last'])

    def test_paths_from_group(self):
        paths = self.doc.paths_from_group(['layer'])
        self.assertEqual([p.start for p in paths], [12, 11])

    def test_filtered_paths(self):
        paths = self.doc.paths(
            group_filter=lambda group: group.get('id') != 'layer',
            path_filter=lambda path: path.get('id') != 'last')
        self.assertEqual([p.element.get('id') for p in paths],
                         ['first', 'middle'])
