from geom_3dface_utils import *

import unittest
import os

# this file's location, use .join() to locate other files at the same directory
#     os.path.join(__location__, 'abc.xyz')
__location__ = os.path.realpath(
    os.path.join(os.getcwd(), os.path.dirname(__file__)))

class TestFace(unittest.TestCase):
    """docstring for TestFace"""

    def test_load(self):
        fault = Face3D()
        fault.read(os.path.join(__location__, 'test_geom_3dface_utils_ex.ts'))
        self.assertEqual(len(fault.points),8286)
        self.assertEqual(len(fault.triangles),15857)

        self.assertEqual(fault.points['1'].name,'1')
        self.assertEqual(
            [p.name for p in fault.triangles[0].points],
            ['10', '9', '8'])
        self.assertEqual(
            [(p0.name, p1.name) for p0,p1 in fault.triangles[0].edges()],
            [('10', '9'), ('10', '8'), ('9', '8')])

class TestReadObj(unittest.TestCase):
    """ Wavefront .obj files """
    def read(self, text):
        import tempfile
        with tempfile.TemporaryDirectory() as d:
            fname = os.path.join(d, 'GM - F1.obj')
            with open(fname, 'w') as f:
                f.write(text)
            fault = Face3D()
            fault.read(fname)
        return fault

    def names(self, fault):
        return [[p.name for p in t.points] for t in fault.triangles]

    def test_same_as_ts(self):
        ts = Face3D()
        ts.read(os.path.join(__location__, 'test_geom_3dface_utils_ex.ts'))
        index = {n: i for i, n in enumerate(ts.points, 1)}
        obj = self.read('\n'.join(
            ['v %r %r %r' % tuple(p.co) for p in ts.points.values()] +
            ['f %i %i %i' % tuple(index[p.name] for p in t.points) for t in ts.triangles]))
        self.assertEqual([p.co for p in obj.points.values()],
                         [p.co for p in ts.points.values()])
        self.assertEqual([t.index for t in obj.triangles], [t.index for t in ts.triangles])
        z = sum(p.co[2] for p in ts.points.values()) / len(ts.points)
        for face in (ts, obj):
            face.set_cutting_plane((0., 0., z), (0., 0., 1.))
        self.assertTrue(ts.search_lines())
        self.assertEqual(obj.search_lines(), ts.search_lines())
        self.assertEqual(obj.search_line(), ts.search_line())

    def test_format_variations(self):
        v = 'v 0 0 0\nv 1 0 0\nv 1 1 0 1.0\nv 0 1 0\n'
        fault = self.read('# comment\nmtllib a.mtl\no F1\n' + v + 'vn 0 0 1\nvt 0 0\n'
                          'f 1/1/1 2//1 3/1\nf -4 -2 -1 # comment\n')
        self.assertEqual(self.names(fault), [['1', '2', '3'], ['1', '3', '4']])
        self.assertEqual(fault.points['3'].co, [1., 1., 0.])
        self.assertEqual(fault.points['1'].in_triangles, fault.triangles)
        self.assertEqual(repr(fault), 'GM - F1 - TSurf with 4 points and 2 triangles')
        # quad is split
        self.assertEqual(self.names(self.read(v + 'f 1 2 3 4')),
                         [['1', '2', '3'], ['1', '3', '4']])

    def test_invalid(self):
        v = 'v 0 0 0\nv 1 0 0\nv 1 1 0\n'
        for bad in ['', v, v + 'f 1 2 4', v + 'f 0 1 2', v + 'f 1 2', 'v 0 0\n']:
            with self.assertRaises(ValueError):
                self.read(bad)

class TestTriangles(unittest.TestCase):
    """docstring for TestTriangles"""

    def test_edges(self):
        t = Triangle([1,3,5])

        self.assertEqual(
            t.edges(),
            [(1,3), (1,5), (3,5)])

        self.assertEqual(
            t.edges([3]),
            [(1,5)])

        self.assertEqual(
            t.edges([(1,5)]),
            [(1,3), (3,5)])

class TestLineIntersectPlane(unittest.TestCase):
    """docstring for TestDataSeries"""

    def test_line_intersect_plane(self):
        # 1 pt, in seg
        self.assertEqual(
            line_intersect_plane((11.,5.,1.), (19.,25.,-1.), (10.,10.,0.), (0.,0.,1.),
                in_segment=False, check_on_plane=True),
            [15.0, 15.0, 0.0])
        # 1 pt, end point
        self.assertEqual(
            line_intersect_plane((11.,5.,1.), (19.,25.,0.), (10.,10.,0.), (0.,0.,1.),
                in_segment=True, check_on_plane=True),
            1)
        # 1 pt, the other end point
        self.assertEqual(
            line_intersect_plane((11.,5.,0.), (19.,25.,1.), (10.,10.,0.), (0.,0.,1.),
                in_segment=True, check_on_plane=True),
            0)
        # on plane, check
        self.assertEqual(
            line_intersect_plane((11.,5.,0.), (19.,25.,0.), (10.,10.,0.), (0.,0.,1.),
                in_segment=False, check_on_plane=True),
            (0,1))
        # on plane, no check
        self.assertEqual(
            line_intersect_plane((11.,5.,0.), (19.,25.,0.), (10.,10.,0.), (0.,0.,1.),
                in_segment=False, check_on_plane=False),
            None)
        # outside seg
        self.assertEqual(
            line_intersect_plane((11.,5.,1.), (19.,25.,10.), (10.,10.,0.), (0.,0.,1.),
                in_segment=True, check_on_plane=True),
            None)
        # outside seg, no extension
        self.assertEqual(
            line_intersect_plane((11.,5.,1.), (7.,-5.,2.), (10.,10.,0.), (0.,0.,1.),
                in_segment=False, check_on_plane=True),
            [15.0, 15.0, 0.0])
        # parallel
        self.assertEqual(
            line_intersect_plane((11.,5.,1.), (19.,25.,1.), (10.,10.,0.), (0.,0.,1.),
                in_segment=False, check_on_plane=True),
            None)

def make_face(points, triangles):
    face = Face3D()
    face.points = {n: Point(n, list(co)) for n, co in points.items()}
    for i, names in enumerate(triangles):
        tri = Triangle([face.points[n] for n in names])
        tri.index = i
        face.triangles.append(tri)
        for n in names:
            face.points[n].in_triangles.append(tri)
    return face

class TestSearchLines(unittest.TestCase):
    def lines_at(self, face, z):
        face.set_cutting_plane((0.0, 0.0, z), (0.0, 0.0, 1.0))
        return face.search_lines()

    def test_separate_pieces(self):
        """ two vertical panels, not connected, with one deeper than the other """
        face = make_face({
            'a': (0., 0., 0.), 'b': (10., 0., 0.), 'c': (10., 0., 10.), 'd': (0., 0., 10.),
            'e': (20., 0., -10.), 'f': (30., 0., -10.), 'g': (30., 0., 10.), 'h': (20., 0., 10.),
            }, ['abc', 'acd', 'efg', 'egh'])
        # 5.0 crosses edges only
        lines = self.lines_at(face, 5.0)
        self.assertEqual(sorted(sorted([l[0][0], l[-1][0]]) for l in lines),
                         [[0., 10.], [20., 30.]])
        self.assertEqual([len(l) for l in lines], [3, 3])
        # original only gets one of them
        self.assertEqual(len(face.search_line()), 3)
        # 0.0 lies on bottom edge of the first panel
        self.assertEqual(len(self.lines_at(face, 0.0)), 2)
        self.assertEqual(len(self.lines_at(face, -5.0)), 1)
        self.assertEqual(self.lines_at(face, 50.0), [])

    def test_through_corners(self):
        """ plane goes along an edge shared by two triangles """
        face = make_face({
            'a': (0., 0., 0.), 'b': (10., 0., 0.), 'c': (5., 0., 10.), 'd': (5., 0., -10.),
            }, ['abc', 'abd'])
        lines = self.lines_at(face, 0.0)
        self.assertEqual([sorted(l) for l in lines], [[[0., 0., 0.], [10., 0., 0.]]])

    def test_closed_loop(self):
        face = make_face({
            'a': (0., 0., 0.), 'b': (10., 0., 0.), 'c': (0., 10., 0.), 't': (3., 3., 10.),
            }, ['abt', 'bct', 'cat'])
        lines = self.lines_at(face, 5.0)
        self.assertEqual(len(lines), 1)
        self.assertEqual(len(lines[0]), 4)
        self.assertEqual(lines[0][0], lines[0][-1])

    def test_branches(self):
        """ three panels sharing one vertical edge, nothing should be lost """
        face = make_face({
            'a': (0., 0., 0.), 'b': (0., 0., 10.),
            'p': (10., 0., 5.), 'q': (-10., 0., 5.), 'r': (0., 10., 5.),
            }, ['abp', 'abq', 'abr'])
        lines = self.lines_at(face, 4.0)
        self.assertEqual(len(lines), 3)

class TestFaultFullCase(unittest.TestCase):
    def test_heavy_real_case(self):
        """
        TODO: should setup lighter case and check solution, this barely checks
        if it runs ok.
        """
        fault = Face3D()
        fault.read(os.path.join(__location__, 'test_geom_3dface_utils_ex.ts'))
        print(fault)

        from mulgrids import mulgrid
        geo = mulgrid(os.path.join(__location__, 'test_geom_3dface_utils_geom.dat'))

        for lay in geo.layerlist:
            print('----- layer:', lay.name, lay.centre)
            fault.set_cutting_plane((0.0,0.0,lay.centre), (0.0,0.0,1.0))
            line = [fault.search_line()]


if __name__ == '__main__':
    unittest.main(verbosity=2)


