import re
import numpy as np
import os
import fnmatch
import matplotlib.pyplot as plt
from cp2k_utils.Elements import ELEMENT_COLOURS
from cp2k_utils.tools import lighten_hex_colour, style_axes


Ha_to_eV = 27.211386

# CP2K .pdos header. Two layouts are recognised:
#
#   CP2K <= 2025 (one header line + column line):
#     # Projected DOS for atomic kind Hf at iteration step i = 0, E(Fermi) =  0.287 a.u.
#     #     MO Eigenvalue [a.u.]      Occupation  s  p  d  f
#
#   CP2K 2026.2+ (several header lines, extra 'Total' column):
#     # Projected DOS for atomic kind Si at iteration step i = 84
#     # E(Fermi) =     0.233711 a.u. =     6.359590 eV
#     # E(HOCO)  =     0.233711 a.u. =     6.359590 eV
#     #          MO Energy[a.u.]      Occupation   Total   s   p   d
#
# Data columns: MO index, energy (Ha), occupation, [Total], one per orbital.
_KIND_RE = re.compile(r'Projected DOS for atomic kind\s+(?P<kind>\S+)')
_FERMI_RE = re.compile(r'E\(Fermi\)\s*=\s*(?P<value>[-+0-9.EeDd]+)\s*a\.u\.')
_HOCO_RE = re.compile(r'E\(HOCO\)\s*=\s*(?P<value>[-+0-9.EeDd]+)\s*a\.u\.')


def _au(text):
    return float(text.replace('D', 'E').replace('d', 'e'))


def read_pdos_file(path):
    """
    Read a CP2K .pdos file (old or 2026.2+ layout).

    Returns a dict with
        kind         atomic kind name from the header
        fermi        E(Fermi) in Ha
        hoco         E(HOCO) in Ha, or None if the file has no E(HOCO) line
        homo         hoco if present, else fermi (Ha)
        orbitals     orbital column names, e.g. ['s', 'p', 'd']
        energies     MO energies (Ha), shape (n,)
        occupations  shape (n,)
        projections  per-orbital projections, shape (n, n_orbitals)
                     (the 2026.2 'Total' column is not included)
    """
    try:
        with open(path) as fh:
            lines = fh.readlines()
    except FileNotFoundError:
        raise
    except OSError as e:
        raise OSError(
            f"Could not read '{path}' ({e}). If it is an online-only OneDrive "
            "file, OneDrive may be failing to download it for Python - check "
            "that OneDrive is running and that automatic file downloads are "
            "allowed for this app.") from e

    header = []
    for line in lines:
        if not line.lstrip().startswith('#'):
            break
        header.append(line.strip())

    first = header[0] if header else (lines[0].strip() if lines else '')
    kind = _KIND_RE.search(first) if header else None
    text = ' '.join(header)
    fermi = _FERMI_RE.search(text)
    if not kind or not fermi:
        what = 'the file is empty' if not lines else f'first line: {first[:100]!r}'
        raise ValueError(f"The file '{path}' does not look like a CP2K PDOS output ({what}).")
    hoco = _HOCO_RE.search(text)

    # Column names: everything after 'Occupation' on the last header line.
    tokens = header[-1].lstrip('#').split()
    lower = [t.lower() for t in tokens]
    if 'occupation' not in lower:
        raise ValueError(f"Could not find the column header line in '{path}' "
                         f"(last header line: {header[-1][:100]!r}).")
    names = tokens[lower.index('occupation') + 1:]
    has_total = bool(names) and names[0].lower() == 'total'
    orbitals = names[1:] if has_total else names

    data = np.atleast_2d(np.loadtxt(lines[len(header):], comments='#'))
    first_orb = 4 if has_total else 3
    if data.shape[1] != first_orb + len(orbitals):
        raise ValueError(f"'{path}': {data.shape[1]} data columns, but the header "
                         f"names {len(names)} after Occupation ({' '.join(names)}).")

    fermi_ha = _au(fermi.group('value'))
    hoco_ha = _au(hoco.group('value')) if hoco else None
    return {
        'kind': kind.group('kind'),
        'fermi': fermi_ha,
        'hoco': hoco_ha,
        'homo': hoco_ha if hoco_ha is not None else fermi_ha,
        'orbitals': orbitals,
        'energies': data[:, 1],
        'occupations': data[:, 2],
        'projections': data[:, first_orb:],
    }



class ElementPDOS:

    def __init__(self,name,index,spin,sigma,ref_energy=None):
        self.name = name
        self.index = index
        self.spin = spin
        self.sigma = sigma
        self.ref_energy = ref_energy   # Ha; None -> this file's E(Fermi) (HOMO)
        self.alpha_file = None
        self.beta_file = None
        self.data = self.load_pdos_data()
    
    def find_files(self):
        files = os.listdir('.')
        k = self.index

        if self.spin:
            self.alpha_file = next(f for f in files if fnmatch.fnmatch(f, f'*ALPHA_k{k}*'))
            self.beta_file = next(f for f in files if fnmatch.fnmatch(f, f'*BETA_k{k}*'))
        else:
            matches = [f for f in files if fnmatch.fnmatch(f, f'*-k{k}*.pdos') or fnmatch.fnmatch(f, f'*k{k}*.pdos')]
            if matches:
                self.alpha_file = matches[0]

    def load_pdos_data(self):
        self.find_files()
        if self.spin:
            return smeared_pdos([self.alpha_file, self.beta_file], self.sigma,
                                ref_energy=self.ref_energy)
        else:
            return smeared_pdos([self.alpha_file], self.sigma, ref_energy=self.ref_energy)
    
    def smear_data(self):

        self.find_files()

        with open(self.alpha_file, 'r') as alpha:
            data = np.loadtxt(alpha)
            header = alpha.readline().rstrip().split()[1:]

        f = 1 / (self.sigma * np.sqrt(2*np.pi))

        f * np.exp( - (E - E_i)**2 / (2 * self.sigma**2) )
    



    # for pdosfilename in pdosfilenames:
    #     with open(pdosfilename, 'r') as fhandle:
    #         match = HEADER_MATCH.match(fhandle.readline().rstrip())
    #         if not match:
    #             raise ValueError(f"The file '{pdosfilename}' does not look like a CP2K PDOS output.")
    #         fermi = float(match.group('Efermi'))
    #         header = fhandle.readline().rstrip().split()[1:]
    #         header[1:3] = [' '.join(header[1:3])]
    #         data = np.loadtxt(fhandle)
    #     alldata.append(data)
    #     orb_headers += header[DENSITY_COLUMN:]
    #     efermi = max(efermi, fermi)





    def extract_orbitals(self):
        x_vals = []
        alpha_orbitals = []
        beta_orbitals = [] if self.spin else None

        n_orbitals = (len(self.data[0]) - 1) // 2 if self.spin else len(self.data[0]) - 1

        for _ in range(n_orbitals):
            alpha_orbitals.append([])
            if self.spin:
                beta_orbitals.append([])

        for row in self.data[1:]:
            x_vals.append(row[0])
            for i in range(n_orbitals):
                alpha_orbitals[i].append(row[i + 1])
                if self.spin:
                    beta_orbitals[i].append(-row[i + 1 + n_orbitals])

        return x_vals, alpha_orbitals, beta_orbitals
    
    def orbital_labels(self):
        """Orbital channel names from the PDOS header, e.g. ['s', 'p', 'd', 'f']."""
        n = (len(self.data[0]) - 1) // 2 if self.spin else len(self.data[0]) - 1
        return [str(h) for h in self.data[0][1:1 + n]]

    def get_ymax(self, xmin, xmax, total=False):
        """Largest |DOS| inside [xmin, xmax]; per orbital, or of the summed
        total if total=True."""
        x_vals, alpha_orbitals, beta_orbitals = self.extract_orbitals()
        x = np.asarray(x_vals)
        window = (x >= xmin) & (x <= xmax)
        if not window.any():
            return 0

        channels = [np.asarray(alpha_orbitals)]
        if self.spin and beta_orbitals:
            channels.append(np.asarray(beta_orbitals))

        if total:
            return max(float(np.max(np.abs(c.sum(axis=0)[window]))) for c in channels)
        return max(float(np.max(np.abs(c[:, window]))) for c in channels)




# Fixed colours for orbital channels, identical for every element so s/p/d/f
# read the same on every per-element plot (Okabe-Ito, colour-blind safe).
ORBITAL_COLOURS = {'s': '#0072B2', 'p': '#D55E00', 'd': '#009E73', 'f': '#CC79A7'}
ORBITAL_FALLBACK = ['#E69F00', '#56B4E9', '#F0E442', '#000000']

plt.rcParams['font.family'] = 'Arial'   # match the CTL plots


def read_pdos_fermi(path):
    """E(Fermi) in Ha from the header of a CP2K .pdos file."""
    return read_pdos_file(path)['fermi']


def read_pdos_homo(path):
    """HOMO in Ha from a CP2K .pdos header: E(HOCO) where the file has it
    (CP2K 2026.2+), otherwise E(Fermi) (the HOMO for OT / insulating runs)."""
    return read_pdos_file(path)['homo']


class PDOSPlotter:
    """
    Energy axis
    -----------
    ref_energy : None | float | str
        What is placed at 0 eV on the x axis.
          None  - this calculation's own HOMO (E(HOCO) in its PDOS headers,
                  or E(Fermi) for files from CP2K before 2026.2).
          float - an absolute eigenvalue in Ha, e.g. the VBM of the pristine
                  cell, so PDOS of different defects / charge states share one
                  axis and can be compared directly.
          str   - path to a .pdos file of the pristine cell; its HOMO is
                  used as the reference: E(HOCO) if the file has one
                  (CP2K 2026.2+), otherwise E(Fermi).
    homo_line : bool
        Dashed vertical line at this calculation's HOMO (on the shifted axis).
    vbm : float | None
        Optional extra dashed vertical line at this x position (eV).

    Appearance / output
    -------------------
    figw, figh, axes_fontsize, ticks_fontsize, legend_fontsize
        Figure size (inches) and font sizes. To match plot_ctl's defaults use
        figw=15, figh=10, axes_fontsize=30, ticks_fontsize=20 (or whatever
        you passed in StyleOptions), legend_fontsize=20.
    labelpad : float
        Gap between the axis labels and the axes (plot_ctl uses 30).
    linewidth : float
        Width of the DOS lines (plot_ctl's formation-energy lines use 3).
    save_format : str | None
        File format for every saved figure, e.g. 'pdf'. None keeps the
        defaults: '<element>_DOS.png', `output`, 'DOS_IPR.png'. When set,
        the extension of `output` is replaced by it.
    dpi : float | None
        Resolution of saved figures (plot_ctl saves at 300). None uses
        matplotlib's default.
    """

    def __init__(self, elements, spin=True, grid=False, sigma=0.003, vbm=None, xmin=-3, xmax=6,
                 figw=25, figh=10, output='DOS.png', axes_fontsize=30, ticks_fontsize=20,
                 legend_fontsize=20, orbital_colours=None, ref_energy=None, homo_line=True,
                 labelpad=20, linewidth=2, save_format=None, dpi=None):
        if isinstance(ref_energy, str):
            ref_energy = read_pdos_homo(ref_energy)
        self.ref_energy = ref_energy
        self.elements = [ElementPDOS(name, i + 1, spin, sigma, ref_energy)
                         for i, name in enumerate(elements)]
        self.spin = spin
        self.grid = grid
        self.vbm = vbm
        self.homo_line = homo_line
        self.xmin = xmin
        self.xmax = xmax
        self.figw = figw
        self.figh = figh
        self.output = output
        self.labelpad = labelpad
        self.linewidth = linewidth
        self.save_format = save_format
        self.dpi = dpi
        self.axes_fontsize = axes_fontsize
        self.ticks_fontsize = ticks_fontsize
        self.legend_fontsize = legend_fontsize
        self.orbital_colours = {**ORBITAL_COLOURS, **(orbital_colours or {})}

    # ---------- shared helpers ----------

    def _new_axes(self):
        fig, ax = plt.subplots(figsize=(self.figw, self.figh))
        ax.set_xlabel('Energy (eV)', size=self.axes_fontsize, labelpad=self.labelpad)
        ax.set_ylabel('Density of States (arb.)', size=self.axes_fontsize, labelpad=self.labelpad)
        if self.homo_line:
            ax.axvline(x=self.homo_position, color='k', linestyle='--', alpha=0.5)
        if self.vbm is not None:
            ax.axvline(x=self.vbm, color='k', linestyle='--', alpha=0.5)
        ax.axhline(y=0, color='k', linestyle='-', lw=1, alpha=0.5)
        return fig, ax

    @property
    def zero_energy(self):
        """Absolute energy (Ha) placed at 0 on the x axis."""
        return self.ref_energy if self.ref_energy is not None else self._get_efermi()

    @property
    def homo_position(self):
        """This calculation's HOMO on the plotted axis (eV)."""
        return (self._get_efermi() - self.zero_energy) * Ha_to_eV

    def _finish_axes(self, ax, ymax):
        ax.set_xlim(self.xmin, self.xmax)
        ymax = np.ceil(ymax * 10) / 10 if ymax > 0.1 else np.ceil(ymax * 100) / 100
        ax.set_ylim([-ymax, ymax] if self.spin else [0, ymax])
        style_axes(ax, self.ticks_fontsize, hide_y=True)
        if self.grid:
            ax.grid(visible=True)
        ax.legend(frameon=False, fontsize=self.legend_fontsize)

    def _filename(self, name):
        """Apply save_format (if set) to a default file name."""
        if self.save_format is None:
            return name
        stem = os.path.splitext(name)[0]
        return f"{stem}.{self.save_format.lstrip('.')}"

    def _save(self, fig, name):
        fig.savefig(self._filename(name), bbox_inches='tight', dpi=self.dpi)

    def _orbital_colour(self, label, i):
        return self.orbital_colours.get(label, ORBITAL_FALLBACK[i % len(ORBITAL_FALLBACK)])

    def _plot_totals(self, ax):
        """One line per element, in its Jmol colour. Returns the y-range needed."""
        ymax = 0
        for element in self.elements:
            x, alpha, beta = element.extract_orbitals()
            color = ELEMENT_COLOURS[element.name]
            ax.plot(x, np.sum(alpha, axis=0), label=element.name, color=color, lw=self.linewidth)
            if self.spin:
                ax.plot(x, np.sum(beta, axis=0), color=color, lw=self.linewidth)
            ymax = max(ymax, element.get_ymax(self.xmin, self.xmax, total=True))
        return ymax

    # ---------- plots ----------

    def plot_individual(self, show=True):
        """
        One figure per element. The element's total DOS is shaded in its Jmol
        colour (so it matches the total plot); each orbital channel is a line
        in a fixed colour shared by all elements (s, p, d, f).
        Saved as '<element>_DOS.png'. Returns {element: (fig, ax)}.
        """
        figs = {}
        for element in self.elements:
            x, alpha, beta = element.extract_orbitals()
            labels = element.orbital_labels()
            el_colour = ELEMENT_COLOURS[element.name]

            fig, ax = self._new_axes()
            ax.set_title(f"{element.name} Density of States", size=40, pad=20)

            tot_a = np.sum(alpha, axis=0)
            ax.fill_between(x, 0, tot_a, color=el_colour, alpha=0.25, lw=0,
                            label=f'{element.name} total')
            ax.plot(x, tot_a, color=el_colour, lw=1, alpha=0.8)
            if self.spin:
                tot_b = np.sum(beta, axis=0)
                ax.fill_between(x, 0, tot_b, color=el_colour, alpha=0.25, lw=0)
                ax.plot(x, tot_b, color=el_colour, lw=1, alpha=0.8)

            for i, (label, alpha_vals) in enumerate(zip(labels, alpha)):
                colour = self._orbital_colour(label, i)
                ax.plot(x, alpha_vals, label=f"{element.name} {label}", color=colour,
                        lw=self.linewidth)
                if self.spin:
                    ax.plot(x, beta[i], color=colour, lw=self.linewidth)

            self._finish_axes(ax, element.get_ymax(self.xmin, self.xmax, total=True))
            self._save(fig, f"{element.name}_DOS.png")
            figs[element.name] = (fig, ax)
            if show:
                plt.show()
        return figs

    def _get_efermi(self):
        # HOMO (Ha) from the PDOS headers - E(HOCO) if present, else E(Fermi) -
        # matching the default reference smeared_pdos uses to shift the x-axis.
        el = self.elements[0]
        files = [el.alpha_file]
        if self.spin and el.beta_file:
            files.append(el.beta_file)
        return max(read_pdos_homo(path) for path in files)

    def plot_total(self, show=True):
        """Total DOS of each element on one figure. Saved as `output`. Returns (fig, ax)."""
        fig, ax = self._new_axes()
        ymax = self._plot_totals(ax)
        self._finish_axes(ax, ymax)
        self._save(fig, self.output)
        if show:
            plt.show()
        return fig, ax

    def plot_ipr(self, ipr_alpha_file='./IPR_output-Alpha.dat',
                 ipr_beta_file='./IPR_output-Beta.dat', show=True, ipr_colour='0.3'):
        """
        Total DOS with the inverse participation ratio of each state as sticks
        on a twin axis. The IPR axis shares its zero with the DOS axis: alpha
        (spin-up) sticks point up, beta (spin-down) sticks point down, matching
        the DOS spin channels. Saved as 'DOS_IPR.png'. Returns (fig, ax, ax_ipr).
        """
        fig, ax = self._new_axes()
        ymax = self._plot_totals(ax)
        self._finish_axes(ax, ymax)

        zero = self.zero_energy

        def read_ipr(path):
            data = np.atleast_2d(np.loadtxt(path))
            return (data[:, 0] - zero) * Ha_to_eV, data[:, 1]

        ax2 = ax.twinx()
        ax2.set_ylabel('IPR', size=self.axes_fontsize, labelpad=self.labelpad)
        # draw the IPR sticks behind the DOS lines
        ax.set_zorder(ax2.get_zorder() + 1)
        ax.patch.set_visible(False)

        xa, ya = read_ipr(ipr_alpha_file)
        ax2.vlines(xa, 0, ya, colors=ipr_colour, linewidth=1.5)
        ipr_max = ya.max() if len(ya) else 0
        if self.spin:
            xb, yb = read_ipr(ipr_beta_file)
            ax2.vlines(xb, 0, -yb, colors=ipr_colour, linewidth=1.5)
            ipr_max = max(ipr_max, yb.max() if len(yb) else 0)

        top = 1.05 * ipr_max if ipr_max > 0 else 1
        ax2.set_ylim([-top, top] if self.spin else [0, top])
        ax2.set_xlim(self.xmin, self.xmax)
        ax2.set_yticks([])
        ax2.set_yticks([], minor=True)

        self._save(fig, "DOS_IPR.png")
        if show:
            plt.show()
        return fig, ax, ax2












def smeared_pdos(pdosfilenames, sigma=0.02, de=0.001, scale=1, total_sum=False, no_header=False,
                 output=None, ref_energy=None):
    """
    Gaussian-smeared PDOS. Energies are returned in eV relative to
    `ref_energy` (Ha) if given, otherwise to the highest HOMO in the file
    headers (E(HOCO) where present, else E(Fermi)). Reads both the old and the
    CP2K 2026.2+ .pdos layouts; the 2026.2 'Total' column is not included.
    """
    files = [read_pdos_file(f) for f in pdosfilenames]
    orb_headers = [o for f in files for o in f['orbitals']]
    efermi = max(f['homo'] for f in files)

    margin = 10 * sigma
    emin = min(np.min(f['energies']) for f in files) - margin
    emax = max(np.max(f['energies']) for f in files) + margin
    ncols = len(orb_headers)
    nmesh = int((emax - emin) / de) + 1
    xmesh = np.linspace(emin, emax, nmesh)
    ymesh = np.zeros((nmesh, ncols))

    fact = de / (sigma * np.sqrt(2.0 * np.pi))

    coloffset = 0
    for f in files:
        ncol = f['projections'].shape[1]
        for idx in range(nmesh):
            func = np.exp(-(xmesh[idx] - f['energies']) ** 2 / (2.0 * sigma ** 2)) * fact
            ymesh[idx, coloffset:(coloffset + ncol)] = func.dot(f['projections'])
        coloffset += ncol

    if total_sum:
        finalsum = np.sum(ymesh, 0) * de
        print("Sum over all meshpoints, per orbital:")
        print(("{:16.8f}" * ncols).format(*finalsum))

    xmesh -= efermi if ref_energy is None else ref_energy
    xmesh *= Ha_to_eV
    ymesh *= scale

    result = []
    if not no_header:
        header_row = ["Energy_[eV]"] + orb_headers
        result.append(header_row)
    for idx in range(nmesh):
        data_row = [xmesh[idx]] + list(ymesh[idx, :])
        result.append(data_row)

    if output:
        with open(output, 'w') as f:
            if not no_header:
                f.write("{:>16}".format("Energy_[eV]") + "".join("{:>16}".format(header) for header in orb_headers) + "\n")
            for row in result[1:]:
                f.write("{:16.8f}".format(row[0]) + "".join("{:16.8f}".format(val) for val in row[1:]) + "\n")

    return result


def pdos_all(elements,spin=True,sigma=0.003,output=True):
    """
    
    """
    
        
    k=0

    for element in elements:
        k=k+1
        for file in os.listdir('.'):
            if fnmatch.fnmatch(file, '*ALPHA_k'+str(k)+'*'):
                alpha=file
        for file in os.listdir('.'):
            if fnmatch.fnmatch(file, '*BETA_k'+str(k)+'*'):
                beta=file
            

        element_name="element"+str(k)
        names={}
        names[element_name] = smeared_pdos([alpha,beta],sigma)

        if output:
            smeared_pdos([alpha,beta],sigma,output=f'{element}_pdos')
            







def pdos_plot(elements,spin=True,sigma=0.003,vbm=0,grid=True,xmin=-3,xmax=6,figw=25,figh=10):
    """
    
    """

        
    k=0
    names={}
    plots={}

    if spin==True:
        for element in elements:
            k=k+1
            for file in os.listdir('.'):
                if fnmatch.fnmatch(file, '*ALPHA_k'+str(k)+'*'):
                    alpha=file
            for file in os.listdir('.'):
                if fnmatch.fnmatch(file, '*BETA_k'+str(k)+'*'):
                    beta=file

            element_no=f"element{k}"
            
            names[element_no] = smeared_pdos([alpha,beta],sigma)
    elif spin==False:
        for element in elements:
            k=k+1
            for file in os.listdir('.'):
                if fnmatch.fnmatch(file, '*-k'+str(k)+'*'+'.pdos'):
                    alpha=file
                elif fnmatch.fnmatch(file, '*k'+str(k)+'*'+'.pdos'):
                    alpha=file

            element_no=f"element{k}"
            
            names[element_no] = smeared_pdos([alpha],sigma)


    n=1
    while n <= len(elements):
    
        x = []
        y = []

        s = []
        p = [] 
        d = [] 
        f = []

        y_2 = []

        s_2 = []
        p_2 = [] 
        d_2 = [] 
        f_2 = []

        i=1

        if spin==True:
            orbs = (len(names[f'element{n}'][0])-1)/2
        elif spin==False:
            orbs = (len(names[f'element{n}'][0])-1)

        while i < len(names[f'element{n}']):

            x.append(names[f'element{n}'][i][0])
            
            s.append(names[f'element{n}'][i][1])

            if orbs == 1:
                y = [s]
                if spin==True:
                    s_2.append(names[f'element{n}'][i][2]*-1)
                    y_2 = [s_2]

            if orbs == 2:
                p.append(names[f'element{n}'][i][2])
                y = [s, p]
                if spin==True:
                    s_2.append(names[f'element{n}'][i][3]*-1)
                    p_2.append(names[f'element{n}'][i][4]*-1)
                    y_2 = [s_2, p_2]

            if orbs == 3:
                p.append(names[f'element{n}'][i][2])
                d.append(names[f'element{n}'][i][3])
                y = [s, p, d]
                if spin==True:
                    s_2.append(names[f'element{n}'][i][4]*-1)
                    p_2.append(names[f'element{n}'][i][5]*-1)
                    d_2.append(names[f'element{n}'][i][6]*-1)
                    y_2 = [s_2, p_2, d_2]

            if orbs == 4:
                p.append(names[f'element{n}'][i][2])
                d.append(names[f'element{n}'][i][3])
                f.append(names[f'element{n}'][i][4])
                y = [s, p, d, f]
                if spin==True:
                    s_2.append(names[f'element{n}'][i][5]*-1)
                    p_2.append(names[f'element{n}'][i][6]*-1)
                    d_2.append(names[f'element{n}'][i][7]*-1)
                    f_2.append(names[f'element{n}'][i][8]*-1)
                    y_2 = [s_2, p_2, d_2, f_2]
                        

            i=i+1

        element_name = f'{elements[n-1]}'
        plots[f'{element_name}_x'] = x
        plots[f'{element_name}_alpha_tot'] = sum(map(np.array, y))
        if spin==True:
            plots[f'{element_name}_beta_tot']  = sum(map(np.array, y_2))


        plt.figure(figsize=(figw,figh))#.set_facecolor('#BCC2C3')
        plt.title(f"{elements[n-1]} Density of States", size=30) 
        plt.xlabel('Energy (eV)', size=20) 
        plt.ylabel('Density of States (arb.)', size=20)


        plt.axvline(x=vbm, color='k', linestyle='--', alpha=0.5)

        plt.axvline(x=0, color='k', linestyle='--', alpha=0.5)
        plt.axhline(y=0, color='k', linestyle='-', alpha=0.5)
        

        plt.plot(x, s, marker = '',c=ELEMENT_COLOURS[elements[n-1]],linestyle='solid', label=f'{elements[n-1]}_s')
        if spin==True:
            plt.plot(x, s_2, marker = '',c=ELEMENT_COLOURS[elements[n-1]],linestyle='solid')
        
        if spin==True:
            ymax = max(max([y for x, y in zip(x, s) if xmin <= x <= xmax]), max([y for x, y in zip(x, s_2) if xmin <= x <= xmax], key=abs))
        elif spin==False:
            ymax = max([y for x, y in zip(x, s) if xmin <= x <= xmax])
        if orbs >= 2:
            plt.plot(x, p, marker = '', label=f'{elements[n-1]}_p',c=lighten_hex_colour(ELEMENT_COLOURS[elements[n-1]],factor=0.5),linestyle='solid')
            if spin==True:
                plt.plot(x, p_2, marker = '',c=lighten_hex_colour(ELEMENT_COLOURS[elements[n-1]],factor=0.5),linestyle='solid')
                ymax = max(ymax, max([y for x, y in zip(x, p) if xmin <= x <= xmax]), max([y for x, y in zip(x, p_2) if xmin <= x <= xmax], key=abs))
            elif spin==False:
                ymax = max([y for x, y in zip(x, s) if xmin <= x <= xmax])
            if orbs >= 3:
                plt.plot(x, d, marker = '', label=f'{elements[n-1]}_d',c=lighten_hex_colour(ELEMENT_COLOURS[elements[n-1]],factor=-0.2),linestyle='solid')
                if spin==True:
                    plt.plot(x, d_2, marker = '',c=lighten_hex_colour(ELEMENT_COLOURS[elements[n-1]],factor=-0.2),linestyle='solid')
                    ymax = max(ymax, max([y for x, y in zip(x, d) if xmin <= x <= xmax]), max([y for x, y in zip(x, d_2) if xmin <= x <= xmax], key=abs))
                elif spin==False:
                    ymax = max([y for x, y in zip(x, s) if xmin <= x <= xmax])
                if orbs >= 4:
                    plt.plot(x, f, marker = '', label=f'{elements[n-1]}_f',c=lighten_hex_colour(ELEMENT_COLOURS[elements[n-1]],factor=-0.5),linestyle='solid')
                    if spin==True:
                        plt.plot(x, f_2, marker = '',c=lighten_hex_colour(ELEMENT_COLOURS[elements[n-1]],factor=-0.5),linestyle='solid')
                        ymax = max(ymax, max([y for x, y in zip(x, f) if xmin <= x <= xmax]), max([y for x, y in zip(x, f_2) if xmin <= x <= xmax], key=abs))
                    elif spin==False:
                        ymax = max([y for x, y in zip(x, s) if xmin <= x <= xmax])

        if grid==True:
            plt.grid(visible=1)
        else:
            plt.grid(visible=0)

        if ymax >= 0.1:
            ymax = np.ceil(ymax*10)/10
        else:
            ymax = np.ceil(ymax*100)/100


        if ymax > 1.0:
            plt.yticks(np.linspace(-ymax,ymax,int(((ymax*5) + 1)/2)*2 + 1),labels=[])
        elif 0.5 < ymax <= 1.0:
            plt.yticks(np.linspace(-ymax,ymax,int(((ymax*20) + 1)/2)*2 + 1),labels=[])
        elif 0.2 < ymax <= 0.5:
            plt.yticks(np.linspace(-ymax,ymax,int(((ymax*40) + 1)/2)*2 + 1),labels=[])
        elif 0.05 < ymax <= 0.2:
            plt.yticks(np.linspace(-ymax,ymax,int(((ymax*80) + 1)/2)*2 + 1),labels=[])
        elif 0.02 < ymax <= 0.05:
            plt.yticks(np.linspace(-ymax,ymax,int(((ymax*400) + 1)/2)*2 + 1),labels=[])
        else:
           plt.yticks(np.linspace(-ymax,ymax,int(((ymax*1000) + 1)/2)*2 + 1),labels=[])
        #plt.yticks([])
        if grid==True:
            plt.xticks(np.linspace(xmin,xmax,int((abs(xmin)+xmax)*4)+1))
        else:
            plt.xticks(np.linspace(xmin,xmax,int((abs(xmin)+xmax))+1))
        
        plt.xlim([xmin,xmax])
        if spin==True:
            plt.ylim([-ymax,ymax])
        elif spin==False:
            plt.ylim([0,ymax])

        plt.legend(markerscale=10.0, fontsize=20)

        plt.savefig(f'{elements[n-1]} Density of States', bbox_inches='tight')

        plt.show()

        n=n+1

    
    plt.figure(figsize=(figw,figh))
    plt.title("Total Density of States", size=40) 
    plt.xlabel('Energy (eV)', size=30) 
    plt.ylabel('Density of States (arb.)', size=30)

    if spin==True:
        ymax = max(max([y for x, y in zip(plots[f'{elements[0]}_x'], plots[f'{elements[0]}_alpha_tot']) if xmin <= x <= xmax]), max([y for x, y in zip(plots[f'{elements[0]}_x'], plots[f'{elements[0]}_beta_tot']) if xmin <= x <= xmax], key=abs))
    elif spin==False:
        ymax = max([y for x, y in zip(plots[f'{elements[0]}_x'], plots[f'{elements[0]}_alpha_tot']) if xmin <= x <= xmax])
    plt.axvline(x=vbm, color='k', linestyle='--', alpha=0.5)

    plt.axvline(x=0, color='k', linestyle='--', alpha=0.5)
    plt.axhline(y=0, color='k', linestyle='-', alpha=0.5)

    j=1
    while j <= len(elements):
        if spin==True:
            ymax = max(ymax,max([y for x, y in zip(plots[f'{elements[j-1]}_x'], plots[f'{elements[j-1]}_alpha_tot']) if xmin <= x <= xmax]), max([y for x, y in zip(plots[f'{elements[j-1]}_x'], plots[f'{elements[j-1]}_beta_tot']) if xmin <= x <= xmax], key=abs))
        if spin==False:
            ymax = max(ymax,max([y for x, y in zip(plots[f'{elements[j-1]}_x'], plots[f'{elements[j-1]}_alpha_tot']) if xmin <= x <= xmax]), key=abs)
        plt.plot(plots[f'{elements[j-1]}_x'], plots[f'{elements[j-1]}_alpha_tot'], marker = '',lw=2,c=ELEMENT_COLOURS[elements[j-1]], label=f'{elements[j-1]}')
        if spin==True:
            plt.plot(plots[f'{elements[j-1]}_x'], plots[f'{elements[j-1]}_beta_tot'],lw=2,c=ELEMENT_COLOURS[elements[j-1]], marker = '')
        j=j+1

    if grid==True:
        plt.grid(visible=1)
    else:
        plt.grid(visible=0)

    ymax = np.ceil(ymax*10)/10
    
    if ymax > 1.0:
        plt.yticks(np.linspace(-ymax,ymax,int(((ymax*5) + 1)/2)*2 + 1),labels=[])
    if 0.5 < ymax <= 1.0:
        plt.yticks(np.linspace(-ymax,ymax,int(((ymax*20) + 1)/2)*2 + 1),labels=[])
    if 0.2 < ymax <= 0.5:
        plt.yticks(np.linspace(-ymax,ymax,int(((ymax*40) + 1)/2)*2 + 1),labels=[])
    if ymax <= 0.2:
        plt.yticks(np.linspace(-ymax,ymax,int(((ymax*80) + 1)/2)*2 + 1),labels=[])
        
    if grid==True:
            plt.xticks(np.linspace(xmin,xmax,int((abs(xmin)+xmax)*4)+1),fontsize=20)
    else:
            plt.xticks(np.linspace(xmin,xmax,int((abs(xmin)+xmax))+1),fontsize=20)

    plt.xlim([xmin,xmax])
    if spin==True:
        plt.ylim([-ymax,ymax])
    if spin==False:
        plt.ylim([0,ymax])

    plt.legend(markerscale=10.0, fontsize=20)

    plt.savefig('Total Density of States', bbox_inches='tight')

    plt.show()



def ipr_pdos_plot(elements,spin=True,sigma=0.003,vbm=0,grid=True,xmin=-3,xmax=6,figw=25,figh=10):
    """
    
    """

        
    k=0
    names={}
    plots={}

    if spin==True:
        for element in elements:
            k=k+1
            for file in os.listdir('.'):
                if fnmatch.fnmatch(file, '*ALPHA_k'+str(k)+'*'):
                    alpha=file
            for file in os.listdir('.'):
                if fnmatch.fnmatch(file, '*BETA_k'+str(k)+'*'):
                    beta=file

            element_no=f"element{k}"
            
            names[element_no] = smeared_pdos([alpha,beta],sigma)
    elif spin==False:
        for element in elements:
            k=k+1
            for file in os.listdir('.'):
                if fnmatch.fnmatch(file, '*-k'+str(k)+'*'+'.pdos'):
                    alpha=file
                elif fnmatch.fnmatch(file, '*k'+str(k)+'*'+'.pdos'):
                    alpha=file

            element_no=f"element{k}"
            
            names[element_no] = smeared_pdos([alpha],sigma)


    n=1
    while n <= len(elements):
    
        x = []
        y = []

        s = []
        p = [] 
        d = [] 
        f = []

        y_2 = []

        s_2 = []
        p_2 = [] 
        d_2 = [] 
        f_2 = []

        i=1

        if spin==True:
            orbs = (len(names[f'element{n}'][0])-1)/2
        elif spin==False:
            orbs = (len(names[f'element{n}'][0])-1)

        while i < len(names[f'element{n}']):

            x.append(names[f'element{n}'][i][0])
            
            s.append(names[f'element{n}'][i][1])

            if orbs == 1:
                y = [s]
                if spin==True:
                    s_2.append(names[f'element{n}'][i][2]*-1)
                    y_2 = [s_2]

            if orbs == 2:
                p.append(names[f'element{n}'][i][2])
                y = [s, p]
                if spin==True:
                    s_2.append(names[f'element{n}'][i][3]*-1)
                    p_2.append(names[f'element{n}'][i][4]*-1)
                    y_2 = [s_2, p_2]

            if orbs == 3:
                p.append(names[f'element{n}'][i][2])
                d.append(names[f'element{n}'][i][3])
                y = [s, p, d]
                if spin==True:
                    s_2.append(names[f'element{n}'][i][4]*-1)
                    p_2.append(names[f'element{n}'][i][5]*-1)
                    d_2.append(names[f'element{n}'][i][6]*-1)
                    y_2 = [s_2, p_2, d_2]

            if orbs == 4:
                p.append(names[f'element{n}'][i][2])
                d.append(names[f'element{n}'][i][3])
                f.append(names[f'element{n}'][i][4])
                y = [s, p, d, f]
                if spin==True:
                    s_2.append(names[f'element{n}'][i][5]*-1)
                    p_2.append(names[f'element{n}'][i][6]*-1)
                    d_2.append(names[f'element{n}'][i][7]*-1)
                    f_2.append(names[f'element{n}'][i][8]*-1)
                    y_2 = [s_2, p_2, d_2, f_2]
                        

            i=i+1

        element_name = f'{elements[n-1]}'
        plots[f'{element_name}_x'] = x
        plots[f'{element_name}_alpha_tot'] = sum(map(np.array, y))
        if spin==True:
            plots[f'{element_name}_beta_tot']  = sum(map(np.array, y_2))

    
    plt.figure(figsize=(figw,figh))
    plt.title("Total Density of States", size=40)
    
    ax = plt.subplot()
    ax.set_xlabel('Energy (eV)', size=30) 
    ax.set_ylabel('Density of States (arb.)', size=30)

    if spin==True:
        ymax = max(max([y for x, y in zip(plots[f'{elements[0]}_x'], plots[f'{elements[0]}_alpha_tot']) if xmin <= x <= xmax]), max([y for x, y in zip(plots[f'{elements[0]}_x'], plots[f'{elements[0]}_beta_tot']) if xmin <= x <= xmax], key=abs))
    elif spin==False:
        ymax = max([y for x, y in zip(plots[f'{elements[0]}_x'], plots[f'{elements[0]}_alpha_tot']) if xmin <= x <= xmax])
    #plt.axvline(x=vbm, color='k', linestyle='--', alpha=0.5)

    #plt.axvline(x=0, color='k', linestyle='--', alpha=0.5)
    ax.axhline(y=0, color='k', linestyle='-', alpha=0.5)

    j=1
    while j <= len(elements):
        if spin==True:
            ymax = max(ymax,max([y for x, y in zip(plots[f'{elements[j-1]}_x'], plots[f'{elements[j-1]}_alpha_tot']) if xmin <= x <= xmax]), max([y for x, y in zip(plots[f'{elements[j-1]}_x'], plots[f'{elements[j-1]}_beta_tot']) if xmin <= x <= xmax], key=abs))
        if spin==False:
            ymax = max(ymax,max([y for x, y in zip(plots[f'{elements[j-1]}_x'], plots[f'{elements[j-1]}_alpha_tot']) if xmin <= x <= xmax]), key=abs)
        ax.plot(plots[f'{elements[j-1]}_x'], plots[f'{elements[j-1]}_alpha_tot'], marker = '',lw=2,c=ELEMENT_COLOURS[elements[j-1]], label=f'{elements[j-1]}')
        if spin==True:
            ax.plot(plots[f'{elements[j-1]}_x'], plots[f'{elements[j-1]}_beta_tot'],lw=2,c=ELEMENT_COLOURS[elements[j-1]], marker = '')
        j=j+1

    if grid==True:
        plt.grid(visible=1)
    else:
        plt.grid(visible=0)

    ymax = np.ceil(ymax*10)/10
    
    if ymax > 1.0:
        plt.yticks(np.linspace(-ymax,ymax,int(((ymax*5) + 1)/2)*2 + 1),labels=[])
    if 0.5 < ymax <= 1.0:
        plt.yticks(np.linspace(-ymax,ymax,int(((ymax*20) + 1)/2)*2 + 1),labels=[])
    if 0.2 < ymax <= 0.5:
        plt.yticks(np.linspace(-ymax,ymax,int(((ymax*40) + 1)/2)*2 + 1),labels=[])
    if ymax <= 0.2:
        plt.yticks(np.linspace(-ymax,ymax,int(((ymax*80) + 1)/2)*2 + 1),labels=[])
        
    if grid==True:
            plt.xticks(np.linspace(xmin,xmax,int((abs(xmin)+xmax)*4)+1),fontsize=20)
    else:
            plt.xticks(np.linspace(xmin,xmax,int((abs(xmin)+xmax))+1),fontsize=20)

    plt.xlim([xmin,xmax])
    if spin==True:
        plt.ylim([-ymax,ymax])
    if spin==False:
        plt.ylim([0,ymax])

    ax2 = ax.twinx()
    ax2.set_ylabel('IPR', size=30)

    ipr_alpha_x = []
    ipr_alpha_y = []
    ipr_beta_x = []
    ipr_beta_y = []

    with open('./IPR_output-Alpha.dat', 'r') as file:
        for line in file:
            columns = line.split()
            ipr_x_alpha.append(float(columns[0])*Ha_to_eV-vbm)
            ipr_y_alpha.append(float(columns[1]))
    with open('./IPR_output-Beta.dat', 'r') as file:
        for line in file:
            columns = line.split()
            ipr_x_beta.append(float(columns[0])*Ha_to_eV-vbm)
            ipr_y_beta.append(float(columns[1]))
   
    for xi, yi in zip(ipr_x_alpha, ipr_y_alpha):
        ax2.vlines(xi, 0, yi, colors='blue', linewidth=1)
    for xi, yi in zip(ipr_x_beta, ipr_y_beta):
        ax2.vlines(xi, 0, yi, colors='orange', linewidth=1)

    
    plt.legend(markerscale=10.0, fontsize=20)

    plt.savefig('Total Density of States', bbox_inches='tight')

    plt.show()