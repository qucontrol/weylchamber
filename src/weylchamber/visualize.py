"""Visualization of two-qubit gates in the Weyl chamber."""

import numpy as np
from matplotlib.patches import FancyArrowPatch
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401 (for 3D plotting)
from mpl_toolkits.mplot3d import proj3d

__all__ = ['WeylChamber']


class WeylChamber:
    """Plot of data in the Weyl chamber.

    The attributes of an instance determine the properties of the plot. Set
    them before calling {meth}`plot` or {meth}`render`. In a Jupyter notebook,
    an instance is displayed as the rendered plot.

    All points in the Weyl chamber are given by their coordinates
    $(c_1, c_2, c_3)$, in units of π.
    """

    A1 = np.array((1, 0, 0))
    """The point (1, 0, 0), locally equivalent to the identity."""

    A2 = np.array((0.5, 0.5, 0))
    """The point (0.5, 0.5, 0), locally equivalent to iSWAP."""

    A3 = np.array((0.5, 0.5, 0.5))
    """The point (0.5, 0.5, 0.5), locally equivalent to SWAP."""

    O = np.array((0, 0, 0))
    """The point (0, 0, 0), locally equivalent to the identity."""

    L = np.array((0.5, 0, 0))
    """The point (0.5, 0, 0), locally equivalent to CNOT."""

    M = np.array((0.75, 0.25, 0))
    """The point (0.75, 0.25, 0), locally equivalent to the point
    {attr}`Q`."""

    N = np.array((0.75, 0.25, 0.25))
    """The point (0.75, 0.25, 0.25), locally equivalent to √SWAP."""

    P = np.array((0.25, 0.25, 0.25))
    """The point (0.25, 0.25, 0.25), locally equivalent to the inverse of
    √SWAP."""

    Q = np.array((0.25, 0.25, 0))
    """The point (0.25, 0.25, 0), locally equivalent to √iSWAP."""

    weyl_points = {
        'A1': A1,
        'A2': A2,
        'A3': A3,
        'O': O,
        'L': L,
        'M': M,
        'N': N,
        'P': P,
        'Q': Q,
    }
    """Dictionary of Weyl chamber point names to $(c_1, c_2, c_3)$ coordinates
    (class attribute).

    Each point name is also a class attribute itself."""

    normal = {
        'W0': (np.sqrt(2.0) / 2.0) * np.array((-1, -1, 0)),
        'W0*': (np.sqrt(2.0) / 2.0) * np.array((1, -1, 0)),
        'W1': (np.sqrt(2.0) / 2.0) * np.array((0, 1, 1)),
    }
    """Dictionary of Weyl chamber region names to normal vectors for the
    surface that separates the region from the polyhedron of perfect entanglers
    (class attribute).

    The normal vectors point outwards from the polyhedron. The three regions
    are:

    - `'W0'`: region from the origin {attr}`O` to the PE polyhedron
    - `'W0*'`: region from the point {attr}`A1` to the PE polyhedron
    - `'W1'`: region from the point {attr}`A3` (SWAP gate) to the PE polyhedron
    """

    anchor = {'W0': L, 'W0*': L, 'W1': A2}
    """Dictionary of Weyl chamber region names to anchor points for the
    {attr}`normal` vectors (class attribute).

    An anchor point is an arbitrary point on the surface that separates the
    region from the polyhedron of perfect entanglers."""

    fig_width: float
    """Figure width, in cm (default: 8.5)."""

    fig_height: float
    """Figure height, in cm (default: 6.0)."""

    left_margin: float
    """Distance from the left figure edge to the axes, in cm (default: 0.0)."""

    bottom_margin: float
    """Distance from the bottom figure edge to the axes, in cm (default:
    0.0)."""

    right_margin: float
    """Distance from the right figure edge to the axes, in cm (default:
    0.3)."""

    top_margin: float
    """Distance from the top figure edge to the axes, in cm (default: 0.0)."""

    azim: float
    """Azimuthal view angle, in degrees (default: -50)."""

    elev: float
    """Elevation view angle, in degrees (default: 20)."""

    dpi: int
    """Resolution, in dots per inch, of a figure that is created by
    {meth}`plot`, or shown interactively (default: 300)."""

    linecolor: str
    """Color to be used when drawing lines, e.g., the edges of the Weyl chamber
    (default: `'black'`)."""

    show_c1_label: bool
    """Whether to show the $c_1$ axis label (default: `True`)."""

    show_c2_label: bool
    """Whether to show the $c_2$ axis label (default: `True`)."""

    show_c3_label: bool
    """Whether to show the $c_3$ axis label (default: `True`)."""

    c1_labelpad: float
    """Padding for the $c_1$ axis label (default: -9)."""

    c2_labelpad: float
    """Padding for the $c_2$ axis label (default: -14)."""

    c3_labelpad: float
    """Padding for the $c_3$ axis label (default: -14)."""

    c1_tickspad: float
    """Padding for the $c_1$ tick labels (default: -6.0)."""

    c2_tickspad: float
    """Padding for the $c_2$ tick labels (default: -4.0)."""

    c3_tickspad: float
    """Padding for the $c_3$ tick labels (default: -6.0)."""

    weyl_edges: list
    """List of the lines that make up the Weyl chamber.

    Each line is a list `[point1, point2, foreground]`, where `point1` and
    `point2` are keys in {attr}`weyl_points`, and `foreground` is a `bool` that
    indicates whether the edge is in the foreground or the background
    (depending on the perspective of the plot). By default, only the edge from
    {attr}`O` to {attr}`A2` is in the background."""

    weyl_edge_fg_properties: dict
    """Properties to be used when drawing the {attr}`weyl_edges` in the
    foreground (default: solid black lines with a width of 0.5)."""

    weyl_edge_bg_properties: dict
    """Properties to be used when drawing the {attr}`weyl_edges` in the
    background (default: dashed black lines with a width of 0.5)."""

    PE_edges: list
    """List of the lines that make up the polyhedron of perfect entanglers, in
    the same format as {attr}`weyl_edges`.

    By default, the edges between {attr}`M` and {attr}`L`, {attr}`Q` and
    {attr}`L`, {attr}`P` and {attr}`Q`, and {attr}`P` and {attr}`A2` are in the
    background."""

    PE_edge_fg_properties: dict
    """Properties to be used when drawing the {attr}`PE_edges` in the
    foreground (default: solid black lines with a width of 0.5)."""

    PE_edge_bg_properties: dict
    """Properties to be used when drawing the {attr}`PE_edges` in the
    background (default: dashed black lines with a width of 0.5)."""

    labels: dict
    """Dictionary of label names to the coordinates $(c_1, c_2, c_3)$ where the
    label should be drawn.

    By default, there is a label next to each of the {attr}`weyl_points`."""

    tex_labels: bool
    """Whether to wrap label names in dollar signs to produce a LaTeX string
    (default: `True`)."""

    label_properties: dict
    """Properties to be used when drawing {attr}`labels` (default: black, with
    the font size `'small'`)."""

    z_axis_left: bool
    """Whether to draw the $c_3$ axis on the left (default: `True`)."""

    grid: bool
    """Whether to show a grid on the panes (default: `False`)."""

    panecolor: 'tuple | None'
    """Color `(r, g, b, alpha)` with values in [0, 1] for the $c_1$, $c_2$, and
    $c_3$ panes, or `None` for the default color of Matplotlib (default:
    `(1.0, 1.0, 1.0, 0.0)`)."""

    facecolor: str
    """Name of the color for the figure background (default: `'None'`, for a
    transparent background)."""

    ticklabelsize: float
    """Font size for the tick labels (default: 7)."""

    full_cube: bool
    """Whether to draw all three axes in the range [0, 1] (default: `False`).

    This may result in a less distorted view of the Weyl chamber."""

    def __init__(self):
        self._fig = None
        self._ax = None
        self._artists = None
        self.azim = -50
        self.elev = 20
        self.dpi = 300
        self.fig_width = 8.5
        self.fig_height = 6.0
        self.left_margin = 0.0
        self.bottom_margin = 0.0
        self.right_margin = 0.3
        self.top_margin = 0.0
        self.linecolor = 'black'
        self.show_c1_label = True
        self.show_c2_label = True
        self.show_c3_label = True
        self.c1_labelpad = -9
        self.c2_labelpad = -14
        self.c3_labelpad = -14
        self.c1_tickspad = -6.0
        self.c2_tickspad = -4.0
        self.c3_tickspad = -6.0
        self.weyl_edge_fg_properties = {
            'color': 'black',
            'linestyle': '-',
            'lw': 0.5,
        }
        self.weyl_edge_bg_properties = {
            'color': 'black',
            'linestyle': '--',
            'lw': 0.5,
        }
        self.PE_edge_fg_properties = {
            'color': 'black',
            'linestyle': '-',
            'lw': 0.5,
        }
        self.PE_edge_bg_properties = {
            'color': 'black',
            'linestyle': '--',
            'lw': 0.5,
        }
        self.weyl_edges = [
            ['O', 'A1', True],
            ['A1', 'A2', True],
            ['A2', 'A3', True],
            ['A3', 'A1', True],
            ['A3', 'O', True],
            ['O', 'A2', False],
        ]
        self.PE_edges = [
            ['L', 'N', True],
            ['L', 'P', True],
            ['N', 'P', True],
            ['N', 'A2', True],
            ['N', 'M', True],
            ['M', 'L', False],
            ['Q', 'L', False],
            ['P', 'Q', False],
            ['P', 'A2', False],
        ]
        self.labels = {
            'A_1': self.A1 + np.array((-0.03, 0.04, 0.00)),
            'A_2': self.A2 + np.array((0.01, 0, -0.01)),
            'A_3': self.A3 + np.array((-0.01, 0, 0)),
            'O': self.O + np.array((-0.025, 0.0, 0.02)),
            'L': self.L + np.array((-0.075, 0, 0.01)),
            'M': self.M + np.array((0.05, -0.01, 0)),
            'N': self.N + np.array((-0.075, 0, 0.009)),
            'P': self.P + np.array((-0.05, 0, 0.008)),
            'Q': self.Q + np.array((0, 0.01, 0.03)),
        }
        self.label_properties = {'color': 'black', 'fontsize': 'small'}
        self.tex_labels = True
        self.z_axis_left = True
        self.grid = False
        self.panecolor = (1.0, 1.0, 1.0, 0.0)
        self.facecolor = 'None'
        self.ticklabelsize = 7
        self.full_cube = False
        self._scatter = []

    @property
    def figsize(self):
        """Tuple (width, height) of the figure size in inches."""
        cm2inch = 0.39370079  # conversion factor cm to inch
        return (self.fig_width * cm2inch, self.fig_height * cm2inch)

    @property
    def fig(self):
        """The figure on which the Weyl chamber has been rendered.

        This is `None` unless {meth}`render` or {meth}`plot` has been called.
        """
        return self._fig

    @property
    def ax(self):
        """The Axes instance on which the Weyl chamber has been rendered.

        This is `None` unless {meth}`render` or {meth}`plot` has been called.
        """
        return self._ax

    @property
    def artists(self):
        """List of rendered artists.

        This includes only artists that were created as part of a plotting
        command, not things like the edges of the Weyl chamber or the perfect
        entanglers polyhedron. It is `None` unless {meth}`render` or
        {meth}`plot` has been called.
        """
        return self._artists

    def _repr_png_(self):  # pragma: no cover
        import matplotlib.pyplot as plt
        from IPython.core.pylabtools import print_figure

        fig = plt.figure(figsize=self.figsize, dpi=self.dpi)
        ax = fig.add_subplot(111, projection='3d')
        self.render(ax)
        fig_data = print_figure(fig, 'png')
        plt.close(fig)
        return fig_data

    def _repr_svg_(self):  # pragma: no cover
        import matplotlib.pyplot as plt
        from IPython.core.pylabtools import print_figure

        fig = plt.figure(figsize=self.figsize, dpi=self.dpi)
        ax = fig.add_subplot(111, projection='3d')
        self.render(ax)
        fig_data = print_figure(fig, 'svg')
        plt.close(fig)
        return fig_data

    def render(self, ax):
        """Render the Weyl chamber on the given axes.

        Arguments:

        - `ax` ({class}`mpl_toolkits.mplot3d.axes3d.Axes3D`): The axes on which
          to render
        """
        self._ax = ax
        self._fig = ax.figure
        self._artists = []
        ax.view_init(elev=self.elev, azim=self.azim)
        ax.patch.set_facecolor(self.facecolor)
        if self.panecolor is not None:
            ax.xaxis.set_pane_color(self.panecolor)
            ax.yaxis.set_pane_color(self.panecolor)
            ax.zaxis.set_pane_color(self.panecolor)
        if self.z_axis_left:
            tmp_planes = ax.zaxis._PLANES
            ax.zaxis._PLANES = (
                tmp_planes[2],
                tmp_planes[3],
                tmp_planes[0],
                tmp_planes[1],
                tmp_planes[4],
                tmp_planes[5],
            )
            ax.zaxis.set_rotate_label(False)
            ax.zaxis.label.set_rotation(90)
        ax.grid(self.grid)
        # background lines
        for P1, P2, fg in self.weyl_edges:
            if not fg:
                self._draw_line(
                    ax, P1, P2, zorder=-1, **self.weyl_edge_bg_properties
                )
        for P1, P2, fg in self.PE_edges:
            if not fg:
                self._draw_line(
                    ax, P1, P2, zorder=-1, **self.PE_edge_bg_properties
                )
        # scatter plots
        for c1, c2, c3, kwargs in self._scatter:
            self._artists.append(ax.scatter3D(c1, c2, c3, **kwargs))
        pass  # plot everything else
        # labels
        for label in self.labels:
            c1, c2, c3 = self.labels[label]
            if self.tex_labels:
                ax.text(c1, c2, c3, "$%s$" % label, **self.label_properties)
            else:
                ax.text(c1, c2, c3, label, **self.label_properties)
        # foreground lines
        for P1, P2, fg in self.weyl_edges:
            if fg:
                self._draw_line(ax, P1, P2, **self.weyl_edge_fg_properties)
        for P1, P2, fg in self.PE_edges:
            if fg:
                self._draw_line(ax, P1, P2, **self.PE_edge_fg_properties)
        ax.set_xlabel(r'$c_1/\pi$')
        ax.set_ylabel(r'$c_2/\pi$')
        ax.set_zlabel(r'$c_3/\pi$')
        if self.full_cube:
            ax.set_xlim(0, 1)
            ax.set_ylim(0, 1)
            ax.set_zlim(0, 1)
        else:
            ax.set_xlim(0, 1)
            ax.set_ylim(0, 0.5)
            ax.set_zlim(0, 0.5)
        if self.show_c1_label:
            ax.set_xlabel(r'$c_1$', labelpad=self.c1_labelpad)
        if self.show_c2_label:
            ax.set_ylabel(r'$c_2$', labelpad=self.c2_labelpad)
        if self.show_c3_label:
            ax.set_zlabel(r'$c_3$', labelpad=self.c3_labelpad)
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 0.5)
        ax.set_zlim(0, 0.5)
        ax.xaxis.set_ticks([0, 0.25, 0.5, 0.75, 1])
        ax.xaxis.set_ticklabels(['0', '', r'$\pi/2$', '', r'$\pi$'])
        ax.yaxis.set_ticks([0, 0.1, 0.2, 0.3, 0.4, 0.5])
        ax.yaxis.set_ticklabels(['0', '', '', '', '', r'$\pi/2$'])
        ax.zaxis.set_ticks([0, 0.1, 0.2, 0.3, 0.4, 0.5])
        ax.zaxis.set_ticklabels(['0', '', '', '', '', r'$\pi/2$'])
        ax.tick_params(axis='x', pad=self.c1_tickspad)
        ax.tick_params(axis='y', pad=self.c2_tickspad)
        ax.tick_params(axis='z', pad=self.c2_tickspad)
        [t.set_va('center') for t in ax.get_yticklabels()]
        [t.set_ha('left') for t in ax.get_yticklabels()]
        [t.set_va('center') for t in ax.get_zticklabels()]
        [t.set_ha('right') for t in ax.get_zticklabels()]

    def plot(self, fig=None):
        """Generate a plot of the Weyl chamber.

        Arguments:

        - `fig` ({class}`matplotlib.figure.Figure` or `None`): The figure on
          which to plot. If `None`, create a new figure with the size
          {attr}`figsize` and the resolution {attr}`dpi`.
        """
        if fig is None:
            import matplotlib.pylab as plt

            fig = plt.figure(figsize=self.figsize, dpi=self.dpi)
        w = self.fig_width - (self.left_margin + self.right_margin)
        h = self.fig_height - (self.bottom_margin + self.top_margin)
        pos = [
            self.left_margin / self.fig_width,
            self.bottom_margin / self.fig_height,
            w / self.fig_width,
            h / self.fig_height,
        ]
        ax = fig.add_axes(pos, projection='3d')
        self.render(ax)

    def scatter(self, c1, c2, c3, **kwargs):
        """Add a scatter plot to the Weyl chamber.

        Arguments:

        - `c1`, `c2`, `c3` (`float` or array-like): Weyl chamber coordinates of
          the points, in units of π
        - `**kwargs`: All keyword arguments will be passed to
          {meth}`mpl_toolkits.mplot3d.axes3d.Axes3D.scatter`.

        The scatter plot will be drawn by {meth}`plot` or {meth}`render`.
        """
        self._scatter.append((c1, c2, c3, kwargs))

    def add_point(self, c1, c2, c3, scatter_index=0, **kwargs):
        """Add a point to a scatter plot with the given `scatter_index`.

        Arguments:

        - `c1`, `c2`, `c3` (`float`): Weyl chamber coordinates of the point, in
          units of π
        - `scatter_index` (`int`): Index of the scatter plot, in the order in
          which the scatter plots were created. If there is no existing scatter
          plot with that index, a new one will be created, with the next
          available index.
        - `**kwargs`: Keyword arguments with which to update the arguments of
          the scatter plot, see {meth}`scatter`
        """
        try:
            c1s, c2s, c3s, kw = self._scatter[scatter_index]
            kw.update(kwargs)
            self._scatter[scatter_index] = (
                np.append(
                    c1s,
                    [
                        c1,
                    ],
                ),
                np.append(
                    c2s,
                    [
                        c2,
                    ],
                ),
                np.append(
                    c3s,
                    [
                        c3,
                    ],
                ),
                kw,
            )
        except IndexError:
            self._scatter.append(
                (
                    np.array(
                        [
                            c1,
                        ]
                    ),
                    np.array(
                        [
                            c2,
                        ]
                    ),
                    np.array(
                        [
                            c3,
                        ]
                    ),
                    kwargs,
                )
            )

    def _draw_line(self, ax, origin, end, **kwargs):
        """Draw a line from `origin` to `end` onto the given axes.

        Both `origin` and `end` must either be 3-tuples, or names of Weyl
        points. All keyword arguments are passed to the `ax.plot` method.
        """
        try:
            if origin in self.weyl_points:
                o1, o2, o3 = self.weyl_points[origin]
            else:
                o1, o2, o3 = origin
        except ValueError:  # pragma: nocover
            raise ValueError(
                "origin '%s' is not in weyl_points "
                "or a list (c1, c2, c3)" % origin
            )
        try:
            if end in self.weyl_points:
                c1, c2, c3 = self.weyl_points[end]
            else:
                c1, c2, c3 = end
        except ValueError:  # pragma: nocover
            raise ValueError(
                "origin '%s' is not in weyl_points "
                "or a list (c1, c2, c3)" % origin
            )
        ax.plot([o1, c1], [o2, c2], [o3, c3], **kwargs)

    def _draw_arrow(self, ax, origin, end, **kwargs):  # pragma: nocover
        # currently undocumented/unused feature, but can be useful when having
        # to mark a point in an error in a publication graphic
        try:
            if origin in self.weyl_points:
                o1, o2, o3 = self.weyl_points[origin]
            else:
                o1, o2, o3 = origin
        except ValueError:  # pragma: nocover
            raise ValueError(
                "origin '%s' is not in weyl_points "
                "or a list (c1, c2, c3)" % origin
            )
        try:
            if end in self.weyl_points:
                c1, c2, c3 = self.weyl_points[end]
            else:
                c1, c2, c3 = end
        except ValueError:  # pragma: nocover
            raise ValueError(
                "origin '%s' is not in weyl_points "
                "or a list (c1, c2, c3)" % origin
            )
        a = _Arrow3D(
            [o1, c1],
            [o2, c2],
            [o3, c3],
            mutation_scale=10,
            lw=1.5,
            arrowstyle="-|>",
            **kwargs,
        )
        ax.add_artist(a)


class _Arrow3D(FancyArrowPatch):  # pragma: no cover
    def __init__(self, xs, ys, zs, *args, **kwargs):
        FancyArrowPatch.__init__(self, (0, 0), (0, 0), *args, **kwargs)
        self._verts3d = xs, ys, zs

    def draw(self, renderer):
        xs3d, ys3d, zs3d = self._verts3d
        xs, ys, zs = proj3d.proj_transform(xs3d, ys3d, zs3d, renderer.M)
        self.set_positions((xs[0], ys[0]), (xs[1], ys[1]))
        FancyArrowPatch.draw(self, renderer)
