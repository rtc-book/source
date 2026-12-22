"""The literature the tuner is built on.

``REFERENCES`` maps a key to a :class:`Reference`. The design methods cite
these in their docstrings, and a design carries the ones it used.
"""

from __future__ import annotations

from dataclasses import dataclass

__all__ = ["REFERENCES", "Reference"]


@dataclass(frozen=True)
class Reference:
    """A publication. ``str()`` gives the full citation and ``short`` the
    author-year form."""

    authors: str
    year: int
    title: str
    where: str
    link: str

    @property
    def short(self) -> str:
        families = [a.split(",")[0].strip() for a in self.authors.split("&")]
        names = " & ".join(families) if len(families) < 3 else f"{families[0]} et al."
        return f"{names} ({self.year})"

    def __str__(self) -> str:
        return f"{self.authors} ({self.year}). {self.title}. {self.where}. {self.link}"


REFERENCES: dict[str, Reference] = {
    # The design equations
    "astrom1984": Reference(
        "Åström, K. J. & Hägglund, T.", 1984,
        "Automatic tuning of simple regulators with specifications on phase and amplitude margins",
        "Automatica 20(5), 645-651", "https://doi.org/10.1016/0005-1098(84)90014-1"),
    "ziegler1942": Reference(
        "Ziegler, J. G. & Nichols, N. B.", 1942,
        "Optimum settings for automatic controllers",
        "Transactions of the ASME 64(8), 759-765", "https://doi.org/10.1115/1.4019264"),
    "astrom2004": Reference(
        "Åström, K. J. & Murray, R. M.", 2004,
        "PID control",
        "Chapter 8 of a draft of Feedback Systems, 3 November 2004, Caltech CDS 101",
        "https://www.cds.caltech.edu/~murray/courses/cds101/fa04/caltech/am04_ch8-3nov04.pdf"),
    # The least load error with limited peaks
    "garpinger2008": Reference(
        "Garpinger, O. & Hägglund, T.", 2008,
        "A software tool for robust PID design",
        "IFAC Proceedings Volumes 41(2), 6416-6421", "https://doi.org/10.3182/20080706-5-KR-1001.01082"),
    "garpinger2009": Reference(
        "Garpinger, O.", 2009,
        "Design of Robust PID Controllers with Constrained Control Signal Activity",
        "Licentiate thesis, Lund University", "https://lup.lub.lu.se/search/files/3401075/8146224.pdf"),
    "astrom1998": Reference(
        "Åström, K. J. & Panagopoulos, H. & Hägglund, T.", 1998,
        "Design of PI controllers based on non-convex optimization",
        "Automatica 34(5), 585-601", "https://doi.org/10.1016/S0005-1098(98)00011-9"),
    "karimi2007": Reference(
        "Karimi, A. & Kunze, M. & Longchamp, R.", 2007,
        "Robust controller design by linear programming with application to a double-axis positioning system",
        "Control Engineering Practice 15(2), 197-208", "https://doi.org/10.1016/j.conengprac.2006.06.002"),
    # The limit on the measurement noise
    "sekara2012": Reference(
        "Šekara, T. B. & Mataušek, M. R.", 2012,
        "PID controller tuning based on the classification of stable, integrating and unstable processes in a "
        "parameter plane",
        "Chapter 6 of Frontiers in Advanced Control Systems, InTech",
        "https://cdn.intechopen.com/pdfs/37947/InTech-Pid_controller_tuning_based_on_the_classification_of_stable_"
        "integrating_and_unstable_processes_in_a_parameter_plane.pdf"),
    "soltesz2017": Reference(
        "Soltesz, K. & Grimholt, C. & Skogestad, S.", 2017,
        "Simultaneous design of proportional-integral-derivative controller and measurement filter by optimisation",
        "IET Control Theory & Applications 11(3), 341-348", "https://doi.org/10.1049/iet-cta.2016.0297"),
    "romerosegovia2014": Reference(
        "Romero Segovia, V. & Hägglund, T. & Åström, K. J.", 2014,
        "Design of measurement noise filters for PID control",
        "IFAC Proceedings Volumes 47(3), 8359-8364", "https://doi.org/10.3182/20140824-6-ZA-1003.01486"),
    # Limits and robustness
    "astrom2002": Reference(
        "Åström, K. J.", 2002,
        "PID control",
        "Chapter 6 of Control System Design, lecture notes",
        "https://www.cds.caltech.edu/~murray/courses/cds101/fa02/caltech/astrom-ch6.pdf"),
    "astrom2021": Reference(
        "Åström, K. J. & Murray, R. M.", 2021,
        "Feedback Systems: An Introduction for Scientists and Engineers",
        "2nd ed., Princeton University Press", "https://fbswiki.org"),
    "garpinger2015": Reference(
        "Garpinger, O.", 2015,
        "Analysis and Design of Software-Based Optimal PID Controllers",
        "Doctoral thesis, Lund University", "https://lucris.lub.lu.se/ws/files/3650342/5275184.pdf"),
    # Tuning rules
    "astrom2006": Reference(
        "Åström, K. J. & Hägglund, T.", 2006,
        "Advanced PID Control",
        "ISA, Research Triangle Park, NC", "https://www.isa.org/products/advanced-pid-control"),
    "hagglund2002": Reference(
        "Hägglund, T. & Åström, K. J.", 2002,
        "Revisiting the Ziegler-Nichols tuning rules for PI control",
        "Asian Journal of Control 4(4), 364-380", "https://doi.org/10.1111/j.1934-6093.2002.tb00076.x"),
    "astrom2004step": Reference(
        "Åström, K. J. & Hägglund, T.", 2004,
        "Revisiting the Ziegler-Nichols step response method for PID control",
        "Journal of Process Control 14(6), 635-650", "https://doi.org/10.1016/j.jprocont.2004.01.002"),
    "skogestad2003": Reference(
        "Skogestad, S.", 2003,
        "Simple analytic rules for model reduction and PID controller tuning",
        "Journal of Process Control 13(4), 291-309", "https://doi.org/10.1016/S0959-1524(02)00062-8"),
    "skogestad2012": Reference(
        "Skogestad, S. & Grimholt, C.", 2012,
        "The SIMC method for smooth PID controller tuning",
        "Chapter 5 of PID Control in the Third Millennium, Springer, 147-175",
        "https://doi.org/10.1007/978-1-4471-2425-2_5"),
    "grimholt2018": Reference(
        "Grimholt, C. & Skogestad, S.", 2018,
        "Optimal PI and PID control of first-order plus delay processes and evaluation of the original and "
        "improved SIMC rules",
        "Journal of Process Control 70, 36-46", "https://doi.org/10.1016/j.jprocont.2018.06.011"),
    # Used to test the PI design
    "preitl2012": Reference(
        "Preitl, S. & Stînean, A.-I. & Precup, R.-E. & Preitl, Z. & Petriu, E. M. & Dragoş, C.-A. & Rădac, M.-B.", 2012,
        "Controller design methods for driving systems based on extensions of symmetrical optimum "
        "method with DC and BLDC motor applications",
        "IFAC Proceedings Volumes 45(3), 264-269", "https://doi.org/10.3182/20120328-3-IT-3014.00045"),
}
