import numpy as np
import numpy.typing as npt
from matplotlib import colors
import matplotlib.pyplot as plt
from pathlib import Path
from dataclasses import dataclass
from argparse import ArgumentParser, RawTextHelpFormatter

DESCRIPTION = """\
Computes the uncoupled phase shift by solving the Lippmann-Schwinger equation.
The code accepts both Hebelers *.dat as well as Miyagis *.bin input file format.

If the *.dat file ending is detected the specified path can either point
directly to the interaction file (not recommended) or be a path template
containing the variables {S}, {J}, {T}, {Tz}, {L1}, {L2} which are set
through the specified arguments. This is consistent with the use for Miyagis
binary files.
"""

# Natural constants to convert k into lab frame energy
# and to convert the interaction potential from the binary file
# format to the *.dat format, because they use a different unit system.
HBARC = 197.326
M = (938.272 + 939.565) / 2.0


@dataclass
class Channel:
    J: int
    Prty: int
    S: int
    Tz: int
    L1: int
    L2: int


def read_interaction_from_bin_file(
    fn: Path,
    channel: Channel,
    with_plot: bool,
) -> tuple[npt.NDArray[np.float64], npt.NDArray[np.float64], npt.NDArray[np.float64]]:
    """
    Read the interaction matrix elements for a given channel from a binary
    interaction file.
    """
    with open(fn, "rb") as fp:
        channel_found = False
        NMesh = int.from_bytes(fp.read(4), byteorder="little", signed=True)
        _ = int.from_bytes(fp.read(4), byteorder="little", signed=True)  # Jmax
        NChan = int.from_bytes(fp.read(4), byteorder="little", signed=True)
        Mesh = np.zeros(NMesh)
        Mesh = np.frombuffer(fp.read(8 * NMesh), count=NMesh, dtype=np.float64)
        Weights = np.zeros(NMesh)
        Weights = np.frombuffer(fp.read(8 * NMesh), count=NMesh, dtype=np.float64)
        if NChan == 0:
            raise RuntimeError("Empty interaction file!")
        # Only initialised here to convince the static checker that v
        # is never unbound
        V = np.zeros(NMesh * NMesh)
        for ichan in range(NChan):
            J_read = int.from_bytes(fp.read(4), byteorder="little", signed=True)
            Prty_read = int.from_bytes(fp.read(4), byteorder="little", signed=True)
            S_read = int.from_bytes(fp.read(4), byteorder="little", signed=True)
            Tz_read = int.from_bytes(fp.read(4), byteorder="little", signed=True)
            Ndim = int.from_bytes(fp.read(4), byteorder="little", signed=True)
            V = np.zeros(Ndim * Ndim)
            V = np.frombuffer(
                fp.read(8 * Ndim * Ndim), count=Ndim * Ndim, dtype=np.float64
            )
            if Ndim == NMesh:
                # This is the single case, only the uncoupled interaction is
                # present
                V = V.reshape((NMesh, NMesh))
                pass
            elif Ndim == 2 * NMesh:
                # This is the triple case. Extract the uncoupled channel
                print(
                    "Warning: Extracting the uncoupled channel of a triplet"
                    "state, is this what you want?"
                )
                V = V.reshape((2 * NMesh, 2 * NMesh))
                V = V[:NMesh, :NMesh]
            else:
                # For safety check against malformed binary files
                raise RuntimeError("Should never happen!")
            if (
                J_read == channel.J
                and Prty_read == channel.Prty
                and S_read == channel.S
                and Tz_read == channel.Tz
            ):
                channel_found = True
                break
        if not channel_found:
            raise RuntimeError(f"Channel {channel} not found in {fn}")
    # Unit conversion:
    V = V * np.pi * M / (2 * HBARC**2)
    vmax = np.max(V)
    if with_plot:
        fig, (ax) = plt.subplots(nrows=1, ncols=1, figsize=(5, 5))
        maxabs = max(abs(V[:NMesh, :NMesh].min()), abs(abs(V)[:NMesh, :NMesh].max()))
        ax.set_xlabel("p [fm^{-1}]")
        ax.set_ylabel("p' [fm^{-1}]")
        ax.set_aspect("equal")
        im = ax.pcolormesh(
            Mesh[:NMesh],
            Mesh[:NMesh],
            V[:NMesh, :NMesh],
            vmin=-maxabs,
            vmax=maxabs,
            cmap="jet",
            rasterized=True,
        )

    return Mesh, Weights, V


def channel2datfn(channel: Channel, fn_template: str) -> Path:
    """
    Converts a channel to a filename
    e.g.
        VNN_N3LO_EM500_SLLJT_{S}.{L1}.{L2}.{J}.{T}_lambda_100.00_Np_100_{Tz}.dat
    """
    # Now find T from L and S and overall anti-symmetrization (-1)^(L+S+T)=-1
    # Because the difference between L2 and L1 is always even it does not
    # matter which L is used.
    T = 1 if (channel.L1 + channel.S) % 2 == 0 else 0
    Tz = ["pp", "np", "nn"][channel.Tz]
    return Path(
        fn_template.format(
            S=channel.S, L1=channel.L1, L2=channel.L2, J=channel.J, T=T, Tz=Tz
        )
    )


def read_interaction_from_dat_file(
    fn: Path, with_plot: bool, NMesh=100
) -> tuple[npt.NDArray[np.float64], npt.NDArray[np.float64], npt.NDArray[np.float64]]:
    """
    Read the interaction from a (Hebeler) *.dat file
    The format is

    Weigth_i Mesh_i
    ...
    Weight_Nmesh Mesh_Nmesh
    k1_1 k2_1 <k1_1 | V | k2_1>
    k1_2 k2_1 <k1_2 | V | k2_1>
    ...
    k1_Nmesh k2_Nmesh <k1_Nmesh | V | k2_Nmesh>
    """
    with open(fn, "r") as fd:
        lines = fd.read().split("\n")[:-1]
        header = lines[:NMesh]
        content = lines[NMesh:]
        weighted_mesh = list(map(lambda s: tuple(map(float, s.split())), header))
        weights = np.array(list(map(lambda x: x[0], weighted_mesh)))
        mesh = np.array(list(map(lambda x: x[1], weighted_mesh)))
    V = np.zeros(shape=(NMesh, NMesh))
    i = 0
    for k1 in range(NMesh):
        for k2 in range(NMesh):
            V[k1, k2] = float(content[i].split()[-1])
            i += 1
    # This plotting code was stolen from Mainz summer school i.e. from Kai
    # to produce exactly the same colours which makes eyeballing a lot easier.
    if with_plot:
        fig, (ax) = plt.subplots(nrows=1, ncols=1, figsize=(5, 5))
        maxabs = max(abs(V[:NMesh, :NMesh].min()), abs(abs(V)[:NMesh, :NMesh].max()))
        ax.set_xlabel("p [fm^{-1}]")
        ax.set_ylabel("p' [fm^{-1}]")
        ax.set_aspect("equal")
        im = ax.pcolormesh(
            mesh[:NMesh],
            mesh[:NMesh],
            V[:NMesh, :NMesh],
            vmin=-maxabs,
            vmax=maxabs,
            cmap="jet",
            rasterized=True,
        )
    return mesh, weights, V


def counter_term(k: np.float64, Lambda: np.float64) -> np.float64:
    """
    Compute the counter term
    """
    return np.log(np.abs((k + Lambda) / (k - Lambda))) / (2 * k)


def compute_phase_shift(
    Mesh: npt.NDArray[np.float64],
    Weights: npt.NDArray[np.float64],
    V: npt.NDArray[np.float64],
    Lambda: np.float64,
    epsilon: np.float64,
    p_i: int,
) -> np.float64:
    """
    Build the matrix problem
        A_ik  K_kj = V_ij
    according to:
        https://indico.mitp.uni-mainz.de/event/279/sessions/995/
            attachments/2959/3432/ExerciseLSE.pdf

    The (on-shell) K-matrix has to be computed for every k_i within the Mesh,
    Then the ith diagonal element yields the phase shift for the k_i momentum
    i.e.

        delta(k_i) = <k_i | K(k_i) | k_i>

    A word of warning: In this code the approximation
        V(pole(k_i)) = V(k_i + epsilon) ~= V(k_i)
                                        ^
                                        Approximation
    was made. A more accurate result would be obtained if V(pole) would
    be interpolated between the neighbouring points e.g. through linear
    or cubic etc... interpolation. THEN HOWEVER the phase shift is
    to be obtained from <k_{Nmesh+1} | K(pole) | k_{NMesh + 1}>,
    i.e. from the LAST DIAGONAL element!
    """
    NMesh: int = len(Mesh)
    p0 = Mesh[p_i] + epsilon
    A = np.zeros(shape=(NMesh + 1, NMesh + 1))
    K = np.zeros(shape=(NMesh + 1, NMesh + 1))

    # Set A for i,j in [0, NMesh]
    A[:NMesh, :NMesh] = np.eye(NMesh) - (2.0 / np.pi) * V[:NMesh, :NMesh] * (
        Weights[:NMesh] * Mesh**2 / (p0**2 - Mesh**2)
    )
    # Set A for i = N + 1, j in [0, NMesh]
    A[NMesh, :NMesh] = (
        (-2.0 / np.pi) * Weights * Mesh**2 * V[p_i, :] / (p0**2 - Mesh**2)
    )
    # Set A for j = N + 1, i in [0, NMesh]
    _sum = np.sum(Weights / (p0**2 - Mesh**2))
    ct = counter_term(p0, Lambda)
    A[:NMesh, NMesh] = (2.0 / np.pi) * p0**2 * V[:, p_i] * (_sum - ct)
    # Set A for i, j = NMesh + 1
    A[NMesh, NMesh] = 1 + 2.0 / np.pi * V[p_i, p_i] * p0**2 * (_sum - ct)
    b_vec = np.zeros(shape=(NMesh + 1,))
    b_vec[:NMesh] = V[:, p_i]
    b_vec[NMesh] = V[p_i, p_i]
    K_pp = np.linalg.solve(A, b_vec)
    K_pp = K_pp[p_i]
    return 180.0 / np.pi * np.arctan(-Mesh[p_i] * K_pp)


def k2E(Mesh):
    """
    Convert the k from inverse Fermi into MeV
    """
    return 2 * Mesh**2 * HBARC**2 / M


def main():
    parser = ArgumentParser(
        prog="phase_shift",
        description=DESCRIPTION,
        formatter_class=RawTextHelpFormatter,
    )
    _ = parser.add_argument("--S", help="Spin quantum number", required=True, type=int)
    _ = parser.add_argument("--L1", help="L1 quantum number", required=True, type=int)
    _ = parser.add_argument("--L2", help="L2 quantum number", required=True, type=int)
    _ = parser.add_argument("--J", help="J quantum number", required=True, type=int)
    _ = parser.add_argument(
        "--Tz",
        help="z-projection of T (-1: pp, 0: np, 1:nn)",
        required=True,
        type=int,
    )
    _ = parser.add_argument(
        "--Lambda",
        help="Cutoff parameter (not to be mistaken with lambda)",
        required=True,
        type=np.float64,
    )
    _ = parser.add_argument(
        "--epsilon",
        help="Epsilon offset for pole subtraction",
        required=True,
        type=np.float64,
    )
    _ = parser.add_argument(
        "--minE",
        help="Minimal energy to be plotted",
        default=0,
        required=False,
        type=np.float64,
    )
    _ = parser.add_argument(
        "--maxE",
        help="Maximal energy to be plotted",
        default=200,
        required=False,
        type=np.float64,
    )
    _ = parser.add_argument(
        "--mindelta",
        help="Minimal phase shift to be plotted",
        default=-180.0,
        required=False,
        type=np.float64,
    )
    _ = parser.add_argument(
        "--maxdelta",
        help="Maximal phase shift to be plotted",
        default=+180.0,
        required=False,
        type=np.float64,
    )
    _ = parser.add_argument(
        "--with_plot",
        help="Plot the interaction matrix",
        required=False,
        default=False,
        action="store_true",
    )
    _ = parser.add_argument(
        "path",
        type=Path,
        help="For binary files: direct filename, for data files a filename template is recommended",
    )
    args = parser.parse_args()
    if abs(args.L1 - args.L2) not in [0, 2]:
        raise RuntimeError("Invalid L1, L2 pair!")
    if args.S not in [0, 1]:
        raise RuntimeError("Invalid S!")
    channel: Channel = Channel(
        J=args.J,
        Prty=(-1) ** args.L1,
        S=args.S,
        Tz=args.Tz,
        L1=args.L1,
        L2=args.L2,
    )
    Lambda = args.Lambda
    eps = args.epsilon
    if ".bin" == args.path.suffix:
        Mesh, Weights, V = read_interaction_from_bin_file(
            args.path, channel, args.with_plot
        )
    elif ".dat" == args.path.suffix:
        filename = Path(channel2datfn(channel, str(args.path)))
        print(f"DEBUG: Loading {filename}")
        Mesh, Weights, V = read_interaction_from_dat_file(filename, args.with_plot)
    else:
        raise RuntimeError("Datatype {args.path.suffix} not supported!")

    phase_shifts = list(
        map(
            lambda i: compute_phase_shift(Mesh, Weights, V, Lambda, eps, i),
            range(len(Mesh)),
        )
    )

    fig, axis = plt.subplots()
    _ = fig.suptitle(f"Phase shift due to {args.path}")
    axis.set_xlim((args.minE, args.maxE))
    axis.set_ylim((args.mindelta, args.maxdelta))
    axis.plot(k2E(Mesh), phase_shifts)
    plt.show()


if __name__ == "__main__":
    main()
