#################################################################################
# V1.3.0 21/11/26
# Author:
# Rodrigo San-José. Contact: rsanjose@vt.edu
# GitHub repository: https://github.com/RodrigoSanJose/GHWs

# This package provides functions to compute the generalized Hamming weights (GHWs)
# of a linear code, as well as its relative generalized Hamming weights, using a
# Brouwer-Zimmermann type of algorithm. 

# ****************************************************************************
#       Copyright (C) 2025 Rodrigo San-José <rsanjose@vt.edu>
#
#    This program is free software: you can redistribute it and/or modify
#    it under the terms of the GNU General Public License as published by
#    the Free Software Foundation, either version 3 of the License, or
#    (at your option) any later version.
#
#    This program is distributed in the hope that it will be useful,
#    but WITHOUT ANY WARRANTY; without even the implied warranty of
#    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#    GNU General Public License for more details.
#
#    You should have received a copy of the GNU General Public License
#    along with this program.  If not, see <http://www.gnu.org/licenses/>.
# ****************************************************************************

# Required imports
# Standard library
from itertools import combinations, islice, product
from multiprocessing import get_context
from multiprocessing.connection import wait
import operator
import os
import signal
import sys
import threading
import warnings
from copy import copy

#Sage imports
from sage.combinat.permutation import Permutation
from sage.combinat.q_analogues import gaussian_binomial
from sage.modules.free_module_element import vector
from sage.arith.srange import srange
from sage.functions.other import ceil
from sage.categories.finite_fields import FiniteFields
from sage.categories.sets_cat import cartesian_product
from sage.matrix.constructor import matrix
from sage.misc.flatten import flatten
from sage.rings.polynomial.polynomial_ring_constructor import PolynomialRing
from sage.arith.misc import gcd, binomial
from sage.coding.cyclic_code import CyclicCode
from sage.coding.linear_code import LinearCode

# int.bit_count (the number of ones of an integer) requires Python >= 3.10
has_bit_count = hasattr(int, 'bit_count')

#################################################################################
# AUXILIARY FUNCTIONS
#################################################################################

def vecwt(w, n, K): 
    r"""
    Computes all the vectors of weight w and length n over the finite field K

    OUTPUT: 
    
    A list of such vectors.

    EXAMPLES:: 
    
        sage: vecwt(2, 3, GF(2))
        [(1, 1, 0), (1, 0, 1), (0, 1, 1)]

    """
    L = []
    Kstar = K.list()[1:]
    fqw = cartesian_product([Kstar for i in range(w)])
    S = combinations(range(n), w) 
    for s in S:
        for i in fqw:
            vec = []
            counter = 0
            for j in range(n):
                if j in s:
                    vec.append(i[counter])
                    counter = counter + 1
                else:
                    vec.append(0)
            L.append(vector(K, vec))
    return L
    
def colwt(w, n, K):
    r"""
    This is an auxiliary function for subspaces_iter (used by the low memory functions).
    It computes all the vectors v of length n such that the last n - w coordinates
    are equal to 0 and Hamming weight between 1 and w (both included).

    OUTPUT:

    A list of such vectors.

    EXAMPLES::

        sage: colwt(2, 3, GF(2))
        [(1, 0, 0), (0, 1, 0), (1, 1, 0)]
    
    """
    L = []
    for i in range(1, w + 1):
        L = L + vecwt(i, w, K)
    return [vector(K, list(i) + [0 for j in range(n - w)]) for i in L]
    
def standard(i, n, K):
    r"""
    Returns the standard vector (0,...,0,1,0,...,0) of length n with a 1 in the i-th
    coordinate and zeroes in the rest, over the finite field K.

    OUTPUT:

    The corresponding standard vector.

    EXAMPLES::

        sage: standard(2, 3, GF(2))
        (0, 0, 1)
    
    """
    temp = [0 for j in range(i)] + [1] + [0 for j in range(i, n - 1)]
    return vector(K, temp)

def is_cyclic(C):
    r""""
    Returns True if the code C is cyclic, and False otherwise.

    OUTPUT:

    True if C is cyclic, False otherwise

    EXAMPLES::

        sage: C = codes.BCHCode(GF(2), 15, 3)
        sage: is_cyclic(C)
        True

        sage: C = codes.BinaryReedMullerCode(2, 4)
        sage: is_cyclic(C)
        False

    """
    G = C.generator_matrix()
    K = C.base_field()
    n = C.length()
    P = Permutation([n] + [i for i in range(1, n)])
    cyc = True
    for i in G:
        if vector(K, P.action(i)) not in C:
            cyc = False
            break
    return cyc

def bch_bound(C):
    r"""
    Returns the BCH bound for the minimum distance of C, 
    if C is a cyclic code.

    OUTPUT:

    The value of the bound.

    EXAMPLES::

        sage: C = codes.BCHCode(GF(2), 15, 3)
        sage: bch_bound(C)
        3

    """
    if not is_cyclic(C):
        raise Exception('The code is not cyclic')
    K = C.base_field()
    k = C.dimension()
    n = C.length()
    G = C.systematic_generator_matrix()
    if k == n:
        return 1
    F = []
    R = PolynomialRing(K, 'x')
    x = R.gens()[0]
    for i in G:
        f = 0
        for j in range(n):
            f = f + i[j] * x**j
        F.append(f)
    g = gcd(F)
    CC = CyclicCode(generator_pol = g, length = n)
    I = CC.defining_set()
    Ibis = I + I # We duplicate I to be able to detect consecutive elements containing
    # both 0 and n - 1
    bound = 1
    for i in range(len(I)):
        consecutive = 0
        for j in range(len(I)):
            if (I[i] + j) % n in Ibis: 
                consecutive = consecutive + 1
            else:
                break
        bound = max(bound, consecutive + 1)
    return bound

def information(G):
    r"""
    Computes a list of information sets inf_sets=[I1,...,Im] for the code generated
    by the matrix G that covers all the entries {1,...,n} (n is the length of C), 
    computes a list gen_mats of generator matrices for C that are systematic in each
    of the information sets in inf_sets, and computes the redundancies of the sets in
    inf_sets.

    OUTPUT:

    A list [inf_sets,gen_mats,redundancy] with three lists. The list inf_sets contains
    the information sets, gen_mats contains the corresponding generator matrices in 
    systematic form, and redundancy contains the values of the redundancies corresponding
    to the information sets in inf_sets.

    EXAMPLES::

        sage: C = codes.BCHCode(GF(2), 15, 3)
        sage: information(C.generator_matrix())
        [[[0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10], [0, 1, 2, 3, 4, 5, 6, 11, 12, 13, 14]],
        [
        [1 0 0 0 0 0 0 0 0 0 0 1 1 0 0]  [0 0 0 0 0 0 0 1 1 0 0 1 0 0 0]
        [0 1 0 0 0 0 0 0 0 0 0 0 1 1 0]  [0 0 0 0 0 0 0 0 1 1 0 0 1 0 0]
        [0 0 1 0 0 0 0 0 0 0 0 0 0 1 1]  [0 0 0 0 0 0 0 0 0 1 1 0 0 1 0]
        [0 0 0 1 0 0 0 0 0 0 0 1 1 0 1]  [0 0 0 0 0 0 0 1 1 0 1 0 0 0 1]
        [0 0 0 0 1 0 0 0 0 0 0 1 0 1 0]  [1 0 0 0 0 0 0 1 0 1 0 0 0 0 0]
        [0 0 0 0 0 1 0 0 0 0 0 0 1 0 1]  [0 1 0 0 0 0 0 0 1 0 1 0 0 0 0]
        [0 0 0 0 0 0 1 0 0 0 0 1 1 1 0]  [0 0 1 0 0 0 0 1 1 1 0 0 0 0 0]
        [0 0 0 0 0 0 0 1 0 0 0 0 1 1 1]  [0 0 0 1 0 0 0 0 1 1 1 0 0 0 0]
        [0 0 0 0 0 0 0 0 1 0 0 1 1 1 1]  [0 0 0 0 1 0 0 1 1 1 1 0 0 0 0]
        [0 0 0 0 0 0 0 0 0 1 0 1 0 1 1]  [0 0 0 0 0 1 0 1 0 1 1 0 0 0 0]
        [0 0 0 0 0 0 0 0 0 0 1 1 0 0 1], [0 0 0 0 0 0 1 1 0 0 1 0 0 0 0]
        ],
        [0, 7]]

    """
    G = G.dense_matrix().rref() # Dense, so that the generator matrices below are dense
    n = G.ncols()
    k = G.rank()
    G = G.matrix_from_rows(range(k)) # We remove the zero rows (if G has redundant rows)
    K = G.base_ring()
    inf_sets = []
    gen_mats = []
    sup = list(matrix_supp(G))
    GG = copy(G)
    P = range(1, n + 1)
    comp = sup # This contains the complement of the coordinates already
    # covered by the information sets in inf_sets
    while comp: # Until the information sets cover the support of C
        GG = G.matrix_from_columns(comp) # We restrict to the columns of G not yet covered

        # We compute an information set
        Itemp = list(GG.pivots())
        Itemp = [comp[i] for i in Itemp] 
        if len(Itemp) == k:
            inf_sets.append(Itemp)
        else: # If the corresponding matrix does not have rank k, we need 
            # to consider information sets with some redundancy 
            G0 = gen_mats[0].columns()
            cols = [G0[i] for i in range(n) if i in Itemp]
            for i in range(n):
                if i not in Itemp and matrix(K, cols + [G0[i]]).rank()>len(Itemp):
                    Itemp.append(i)
                    cols.append(G0[i])
                if len(Itemp) == k:
                    break
            inf_sets.append(sorted(Itemp))

        # We construct the corresponding generator matrix
        Itemp2 = [i + 1 for i in Itemp]
        # This permutation puts the indices in Itemp in the first positions
        P = Permutation(Itemp2 + [i for i in range(1, n + 1) if i not in Itemp2])
        # We put the columns associated to the indices of Itemp first, and 
        # compute the reduced row echelon form
        PG = G.matrix_from_columns([i - 1 for i in P]).rref()
        # We go back to the initial ordering of the columns
        PPG = PG.matrix_from_columns([i - 1 for i in P.inverse()])
        gen_mats.append(PPG)        
    
        I = flatten(inf_sets)
        comp = [i for i in sup if i not in I]
    # We compute the redundancies
    redundancy = [0] 
    for i in range(1, len(inf_sets)):
        previous = inf_sets[:i]
        previous = list(set([j for y in previous for j in y])) # ALl indices covered by
        # previous = inf_sets[:i]
        red = [y for y in inf_sets[i] if y in previous]
        redundancy.append(len(red))
    return [inf_sets, gen_mats, redundancy]

#################################################################################
# MAIN FUNCTIONS   
#################################################################################

def matrix_supp(M):
    r"""
    Returns the support of row space of the matrix M. This is equivalent to
    computing the union of the supports of the rows.

    OUTPUT:

    The support of the rowspace of M, as a set.

    EXAMPLES::

        sage: M = matrix(GF(2), [[1,0,1,0],[1,1,0,0]])
        sage: matrix_supp(M)
        {0, 1, 2}
    
    """
    if isinstance(M, (list, tuple)): # A list of vectors
        M = matrix(M)
    sup = set()
    for i in range(M.nrows()): # Faster than computing the supports of the rows as vectors
        sup.update(M.nonzero_positions_in_row(i))
    return sup

def binary_rows(M):
    r"""
    Returns the rows of the binary matrix M as integers: the bit c of the integer
    of a row (counting from the least significant bit, starting at 0) is the entry
    of that row in the column c. These integers are used by binary_supp and
    binary_rank.

    OUTPUT:

    The list of the rows of M as integers.

    EXAMPLES::

        sage: M = matrix(GF(2), [[1,0,1,0],[1,1,0,0]])
        sage: binary_rows(M)
        [5, 3]
    
    """
    return [sum(1 << c for c in M.nonzero_positions_in_row(i)) for i in range(M.nrows())]

def binary_supp(R, B, y):
    r"""
    Returns the cardinality of the support of the row space of mat * N, where mat
    is a binary matrix, given by the list R of the positions of the ones in each of
    its rows, and N is the matrix formed by the rows in the positions of y of a
    binary matrix, whose rows are given as integers in the list B (see binary_rows).
    This is the same as len(matrix_supp(mat * N)), but faster: over GF(2), each row
    of mat * N is the sum (XOR) of the rows of N in the positions of the ones of the
    corresponding row of mat, and the support of the row space is the union (OR) of
    the supports of its rows.

    OUTPUT:

    The cardinality of the support of the row space of mat * N.

    EXAMPLES::

        sage: G = matrix(GF(2), [[1,0,0,1,1],[0,1,0,1,0],[0,0,1,0,1]])
        sage: mat = matrix(GF(2), [[1,0,1],[0,1,1]])
        sage: R = [mat.nonzero_positions_in_row(i) for i in range(mat.nrows())]
        sage: y = (0, 1, 2)
        sage: binary_supp(R, binary_rows(G), y)
        5
        sage: len(matrix_supp(mat * G.matrix_from_rows(y)))
        5
    
    """
    s = 0
    for a in R:
        x = 0
        for t in a:
            x = x ^ B[y[t]]
        s = s | x
    if has_bit_count:
        return s.bit_count()
    return bin(s).count('1')

def binary_rank(R, S, y):
    r"""
    Returns the rank of mat * N, where mat and N are as in binary_supp, but with the
    rows of the binary matrix that gives N in the list S. In the functions for the
    RGHWs, S contains the rows of j * H2^T as integers, where j is a generator matrix
    of C and H2 is a parity check matrix of C2. Then the subspace given by mat and y
    intersects C2 trivially if and only if this rank is equal to its dimension.

    OUTPUT:

    The rank of mat * N.

    EXAMPLES::

        sage: N = matrix(GF(2), [[1,1,0],[0,1,1],[1,0,1]])
        sage: mat = matrix(GF(2), [[1,1,0],[0,0,1]])
        sage: R = [mat.nonzero_positions_in_row(i) for i in range(mat.nrows())]
        sage: binary_rank(R, binary_rows(N), (0, 1, 2))
        1
        sage: (mat * N).rank()
        1
    
    """
    basis = {} # Rows in echelon form, indexed by their leading bit
    for a in R:
        x = 0
        for t in a:
            x = x ^ S[y[t]]
        while x != 0 and x.bit_length() - 1 in basis:
            x = x ^ basis[x.bit_length() - 1]
        if x != 0:
            basis[x.bit_length() - 1] = x
    return len(basis)

# With ncpus > 1, the steps with fewer candidates than this run serially, since starting the
# worker processes takes about 10-25 ms. Over GF(2), where a candidate is about 20 times
# cheaper, the threshold is 20 times larger
PARALLEL_MIN_CANDIDATES = 20000

def fork_is_unsafe():
    r"""
    This is an auxiliary function for search_step and spectrum_step. It returns True, with a
    warning that ncpus is ignored (Python usually shows it only once), on macOS and while
    SIGCHLD is ignored: then the steps that would run in parallel run in a single process
    instead. On macOS, fork is unsafe: with Apple's Accelerate, for instance, a crash in a worker
    process can make a matrix product of Sage return a zero matrix instead of raising an error,
    which gives a wrong result. While SIGCHLD is ignored, the system removes each worker as soon
    as it ends, so its exit code is lost: the pipes that multiprocessing keeps for it would stay
    open, and stopping it could kill another process that got the same process ID.
    """
    if sys.platform == 'darwin':
        warnings.warn('ncpus is ignored on macOS, where the search runs in a single process (fork '
                      'is unsafe there)')
        return True
    if signal.getsignal(signal.SIGCHLD) == signal.SIG_IGN:
        warnings.warn('ncpus is ignored while SIGCHLD is ignored (the worker processes could not '
                      'be waited for), and the search runs in a single process')
        return True
    return False

def run_batch(writer, lifeline, lifeline_end, scan, k, w, rrefs, args, i, ncpus, by_supports):
    r"""
    This is an auxiliary function for parallel_batches, which runs in a worker process. It
    applies scan to the supports of size w of range(k) and to the reduced row echelon forms in
    rrefs, with the remaining arguments args, but only to the supports (if by_supports is True)
    or to the matrices (otherwise) in the positions i, i + ncpus, i + 2 * ncpus, ... It sends
    the result through writer (or the exception raised, if any). The worker ignores Ctrl-C,
    and it ends when the parent process closes lifeline_end, its end of the pipe lifeline (see
    end_with_parent).
    """
    signal.signal(signal.SIGINT, signal.SIG_IGN)
    os.close(lifeline_end) # The copy of the end of the parent (so that its closing is seen)
    threading.Thread(target=end_with_parent, args=(lifeline,), daemon=True).start()
    supports = combinations(range(k), w)
    if by_supports:
        supports = islice(supports, i, None, ncpus)
    else:
        rrefs = rrefs[i::ncpus]
    try:
        writer.send((True, scan(supports, rrefs, *args)))
    except Exception as e:
        writer.send((False, e))
    writer.close()

def end_with_parent(lifeline):
    r"""
    This is an auxiliary function for run_batch, which runs in a thread of each worker process.
    Nothing is written in the pipe lifeline, so reading from it returns when the parent closes
    its end, which it does when the step finishes or is stopped (and which also happens if the
    parent ends). Then this ends the worker, as soon as this thread can run (it needs the
    interpreter lock, which a long call to compiled code may hold).
    """
    os.read(lifeline, 1)
    os._exit(0)

def start_workers(workers, lifeline, lifeline_end, scan, k, w, rrefs, args, ncpus, by_supports):
    r"""
    This is an auxiliary function for parallel_batches. It starts ncpus worker processes (see
    run_batch), and it appends each of them to the list workers before it starts, with the two
    ends of its pipe.
    """
    context = get_context('fork')
    for i in range(ncpus):
        reader, writer = context.Pipe(duplex=False)
        # The workers are forked, so they get the data of the step without pickling it (but each
        # of them may end up copying most of it, since Python writes the reference counts of the
        # objects that it reads)
        p = context.Process(target=run_batch, args=(writer, lifeline, lifeline_end, scan, k, w,
                                                    rrefs, args, i, ncpus, by_supports))
        workers.append((p, reader, writer))
        p.start()
        writer.close() # Only the worker writes in its pipe

def worker_results(workers):
    r"""
    This is an auxiliary function for parallel_batches. It yields the results of the workers
    (see run_batch) as they arrive, and it raises the exception of a worker, if any.
    """
    pending = [reader for p, reader, writer in workers]
    while pending:
        for reader in wait(pending): # The pipes with a result
            pending.remove(reader)
            try:
                finished, value = reader.recv()
            except EOFError:
                raise Exception('A worker process ended without sending its result')
            if not finished: # The exception raised in the worker
                raise value
            yield value

def stop_workers(workers):
    r"""
    This is an auxiliary function for parallel_batches. It stops the workers that have started
    (they also end by themselves, see end_with_parent), and it closes their processes and the
    ends of their pipes.
    """
    for p, reader, writer in workers:
        if p.pid is not None: # It has started
            p.kill() # SIGKILL, which (unlike SIGTERM) cannot be ignored
            p.join()
            # This closes the pipes that multiprocessing keeps for the process, which otherwise
            # stay open while p is referenced (for instance, from the traceback of an exception).
            # If SIGCHLD is ignored, the exit code is unknown and close would raise an exception
            if p.exitcode is not None:
                p.close()
        reader.close()
        writer.close()

def parallel_batches(scan, k, w, rrefs, args, ncpus):
    r"""
    This is an auxiliary function for search_step and spectrum_step. It divides the step with
    supports of size w into ncpus batches, which take every ncpus-th support (or every ncpus-th
    reduced row echelon form, if there are more of them), and it yields the results of scan on
    the batches (see run_batch) as they finish. Each batch runs in its own process, created
    with fork, and the processes that are still running are stopped when this generator is
    closed.
    """
    # Taking every ncpus-th support, no batch has to skip the supports of the others first
    # (which is too slow when there are many of them)
    by_supports = binomial(k, w) >= len(rrefs)
    workers = [] # The processes, with the two ends of their pipes
    lifeline, lifeline_end = os.pipe() # The workers end when lifeline_end is closed
    try:
        start_workers(workers, lifeline, lifeline_end, scan, k, w, rrefs, args, ncpus,
                      by_supports)
        yield from worker_results(workers)
    finally:
        # This comes first, and Ctrl-C cannot interrupt it before the pipe is closed, so the
        # workers end even if Ctrl-C interrupts what follows (a worker whose start was
        # interrupted may remain as a zombie, without running, until the parent ends, and some
        # pipes of multiprocessing may stay open; an interrupted stop may also leave an ended
        # worker in multiprocessing.active_children()). This assumes that no other parallel step
        # runs at the same time in this process (for instance, in another thread), since its
        # workers would inherit lifeline_end. The loops are in other functions, since in Python
        # 3.13 an interrupt at the end of some loops skips the finally clauses of the function
        os.close(lifeline_end)
        os.close(lifeline)
        stop_workers(workers)

def scan_step(supports, rrefs, gens, binary, ub, stop, verbose=False):
    r"""
    This is an auxiliary function for GHW, hierarchy and GHW_bound. For every support y in
    supports (subsets of size w of the message coordinates), every reduced row echelon form
    mat in rrefs (r x w) and every generator matrix j in gens, it computes the cardinality
    of the support of the row space of mat times the rows of j in the positions of y. It
    returns the minimum of ub and these cardinalities, as soon as this minimum is at most
    stop. Over GF(2) (binary=True), each matrix of rrefs is given by the positions of the
    ones in its rows, and each matrix of gens by its rows as integers (see binary_supp).

    OUTPUT:

    The minimum of ub and these cardinalities (or the first one that is at most stop).

    EXAMPLES::

        sage: G = matrix(GF(3), [[1, 0, 1, 1], [0, 1, 1, 2]])
        sage: scan_step([(0, 1)], subspaces(1, 2, 2, GF(3)), [G], False, 4, 0)
        3
    
    """
    for y in supports: # All possible supports of weight w
        # The matrix with the columns of mat in the positions of y (and zero elsewhere),
        # times j, is equal to mat times the rows of j in the positions of y
        if binary:
            gen_rows = gens
        else:
            gen_rows = [j.matrix_from_rows(y) for j in gens]
        for mat in rrefs:
            for j in gen_rows:
                if binary:
                    supptemp = binary_supp(mat, j, y)
                else:
                    supptemp = len(matrix_supp(mat * j))
                if supptemp < ub:
                    ub = supptemp
                    if verbose:
                        print('Subspace with cardinality of support', supptemp, 'found')
                    if ub <= stop:
                        return ub
    return ub

def rscan_step(supports, rrefs, gens, binary, H2, ub, stop, verbose=False):
    r"""
    This is an auxiliary function for RGHW, rhierarchy and RGHW_bound. It is scan_step for
    the subspaces that intersect C2 trivially, where H2 is a parity check matrix of C2. Over
    GF(2), each element of gens is the pair of the rows of a generator matrix j and of the
    rows of j * H2^T, as integers (see binary_rank).

    OUTPUT:

    The minimum of ub and these cardinalities (or the first one that is at most stop).

    EXAMPLES::

        sage: G = matrix(GF(3), [[1, 0, 1, 1], [0, 1, 1, 2]])
        sage: H2 = LinearCode(G[:1]).parity_check_matrix()
        sage: rscan_step([(0,), (1,)], subspaces(1, 1, 1, GF(3)), [G], False, H2, 4, 0)
        3
    
    """
    for y in supports: # All possible supports of weight w
        # The matrix with the columns of mat in the positions of y (and zero elsewhere),
        # times j, is equal to mat times the rows of j in the positions of y
        if binary:
            gen_rows = gens
        else:
            gen_rows = [j.matrix_from_rows(y) for j in gens]
        for mat in rrefs:
            for j in gen_rows:
                if binary:
                    supptemp = binary_supp(mat, j[0], y)
                else:
                    Mtempj = mat * j
                    supptemp = len(matrix_supp(Mtempj))
                if supptemp < ub:
                    if binary:
                        interd = len(mat) - binary_rank(mat, j[1], y)
                    else:
                        interd = Mtempj.nrows() - (H2 * Mtempj.transpose()).rank()
                    if interd == 0: # The subspace intersects C2 trivially
                        if verbose:
                            print('Subspace with cardinality of support', supptemp, 'found')
                        ub = supptemp
                        if ub <= stop:
                            return ub
    return ub

def search_step(k, w, rrefs, gens, binary, ub, stop, verbose=False, ncpus=1, H2=None):
    r"""
    This is an auxiliary function for GHW, hierarchy and GHW_bound (and, with H2, for RGHW,
    rhierarchy and RGHW_bound). It computes one step of the search, for the subspaces whose
    supports in the message coordinates have size w: it returns scan_step (or rscan_step)
    for all the supports of size w of range(k), that is, the minimum of ub and the
    cardinalities of the supports of these subspaces (or the first one that is at most stop).
    With ncpus > 1, if the step has enough candidates (see PARALLEL_MIN_CANDIDATES), it is
    divided into ncpus batches that run in parallel (see parallel_batches), except on macOS and
    while SIGCHLD is ignored (see fork_is_unsafe). The result is the same, but with verbose=True
    only the improvements seen as the batches finish are printed.

    OUTPUT:

    The minimum of ub and these cardinalities (or the first one that is at most stop).

    EXAMPLES::

        sage: G = matrix(GF(3), [[1, 0, 1, 1], [0, 1, 1, 2]])
        sage: search_step(2, 1, subspaces(1, 1, 1, GF(3)), [G], False, 4, 0)
        3
    
    """
    if H2 is None:
        scan, args = scan_step, (gens, binary, ub, stop)
    else:
        scan, args = rscan_step, (gens, binary, H2, ub, stop)
    candidates = binomial(k, w) * len(rrefs) * len(gens)
    if (ncpus == 1 or candidates < PARALLEL_MIN_CANDIDATES * (20 if binary else 1)
            or fork_is_unsafe()):
        return scan(combinations(range(k), w), rrefs, *args, verbose)
    results = parallel_batches(scan, k, w, rrefs, args, ncpus)
    try:
        ub = min_result(results, ub, stop, verbose)
    finally:
        results.close() # This stops the workers (see parallel_batches)
    return ub

def min_result(results, ub, stop, verbose=False):
    r"""
    This is an auxiliary function for search_step. It returns the minimum of ub and the values
    in results (the results of the batches of a step, see parallel_batches), as soon as it is
    at most stop, which makes the other batches unnecessary.
    """
    for value in results:
        if value < ub:
            ub = value
            if verbose:
                print('Subspace with cardinality of support', ub, 'found')
            if ub <= stop:
                return ub
    return ub

def count_step(supports, rrefs, G, binary, subspace_list=False):
    r"""
    This is an auxiliary function for higher_spectrum. For every support y in supports and
    every reduced row echelon form mat in rrefs, it computes the cardinality of the support of
    the subspace given by mat times the rows of G in the positions of y. Over GF(2)
    (binary=True), G is given by its rows as integers, and each matrix of rrefs by the
    positions of the ones in its rows (see binary_supp).

    OUTPUT:

    A dictionary with the number of these subspaces for each cardinality of the support, and
    a dictionary with the lists of these subspaces (empty if subspace_list=False).

    EXAMPLES::

        sage: G = matrix(GF(3), [[1, 0, 1, 1], [0, 1, 1, 2]])
        sage: count_step([(0,), (1,)], subspaces(1, 1, 1, GF(3)), G, False)
        ({3: 2}, {})
    
    """
    counts = {}
    lists = {}
    for y in supports: # All possible supports of weight w
        # The matrix with the columns of mat in the positions of y (and zero elsewhere),
        # times G, is equal to mat times the rows of G in the positions of y
        if not binary:
            G_rows = G.matrix_from_rows(y)
        for mat in rrefs:
            if binary:
                supptemp = binary_supp(mat, G, y)
            else:
                Mtemp = mat * G_rows
                supptemp = len(matrix_supp(Mtemp))
            counts[supptemp] = counts.get(supptemp, 0) + 1
            if subspace_list:
                lists.setdefault(supptemp, []).append(Mtemp)
    return counts, lists

def rcount_step(supports, rrefs, G, binary, H2, subspace_list=False):
    r"""
    This is an auxiliary function for rhigher_spectrum. It is count_step for the subspaces
    that intersect C2 trivially, where H2 is a parity check matrix of C2. Over GF(2), G is
    given by the pair of the rows of G and of the rows of G * H2^T, as integers (see
    binary_rank).

    OUTPUT:

    A dictionary with the number of these subspaces for each cardinality of the support, and
    a dictionary with the lists of these subspaces (empty if subspace_list=False).

    EXAMPLES::

        sage: G = matrix(GF(3), [[1, 0, 1, 1], [0, 1, 1, 2]])
        sage: H2 = LinearCode(G[:1]).parity_check_matrix()
        sage: rcount_step([(0,), (1,)], subspaces(1, 1, 1, GF(3)), G, False, H2)
        ({3: 1}, {})
    
    """
    counts = {}
    lists = {}
    for y in supports: # All possible supports of weight w
        # The matrix with the columns of mat in the positions of y (and zero elsewhere),
        # times G, is equal to mat times the rows of G in the positions of y
        if not binary:
            G_rows = G.matrix_from_rows(y)
        for mat in rrefs:
            if binary:
                if binary_rank(mat, G[1], y) < len(mat): # The subspace intersects C2
                    continue
                supptemp = binary_supp(mat, G[0], y)
            else:
                Mtemp = mat * G_rows
                if (H2 * Mtemp.transpose()).rank() < Mtemp.nrows(): # It intersects C2
                    continue
                supptemp = len(matrix_supp(Mtemp))
            counts[supptemp] = counts.get(supptemp, 0) + 1
            if subspace_list:
                lists.setdefault(supptemp, []).append(Mtemp)
    return counts, lists

def spectrum_step(k, w, rrefs, G, binary, subspace_list=False, ncpus=1, H2=None):
    r"""
    This is an auxiliary function for higher_spectrum (and, with H2, for rhigher_spectrum).
    It returns count_step (or rcount_step) for all the supports of size w of range(k). With
    ncpus > 1 and subspace_list=False, if the step has enough candidates (see
    PARALLEL_MIN_CANDIDATES), it is divided into ncpus batches that run in parallel (see
    parallel_batches), and their counts are added, except on macOS and while SIGCHLD is ignored
    (see fork_is_unsafe).

    OUTPUT:

    A dictionary with the number of these subspaces for each cardinality of the support, and
    a dictionary with the lists of these subspaces (empty if subspace_list=False).

    EXAMPLES::

        sage: G = matrix(GF(3), [[1, 0, 1, 1], [0, 1, 1, 2]])
        sage: spectrum_step(2, 1, subspaces(1, 1, 1, GF(3)), G, False)
        ({3: 2}, {})
    
    """
    if H2 is None:
        count, args = count_step, (G, binary, subspace_list)
    else:
        count, args = rcount_step, (G, binary, H2, subspace_list)
    candidates = binomial(k, w) * len(rrefs)
    if (ncpus == 1 or subspace_list or candidates < PARALLEL_MIN_CANDIDATES * (20 if binary else 1)
            or fork_is_unsafe()):
        return count(combinations(range(k), w), rrefs, *args)
    results = parallel_batches(count, k, w, rrefs, args, ncpus)
    try:
        counts = total_counts(results)
    finally:
        results.close() # This stops the workers (see parallel_batches)
    return counts, {}

def total_counts(results):
    r"""
    This is an auxiliary function for spectrum_step. It adds the counts in results (the
    results of the batches of a step, see parallel_batches).
    """
    counts = {}
    for batch_counts, batch_lists in results:
        for key in batch_counts:
            counts[key] = counts.get(key, 0) + batch_counts[key]
    return counts

def nonzero_columns(j, K):
    r"""
    This is an auxiliary function for subspaces. It computes all the nonzero vectors of
    length j over the finite field K, as lists, in the same order as colwt(j, j, K): by
    weight, then by support, and then by their nonzero entries.

    OUTPUT:

    A list of such vectors, as lists.

    EXAMPLES::

        sage: nonzero_columns(2, GF(2))
        [[1, 0], [0, 1], [1, 1]]
        sage: nonzero_columns(2, GF(3)) == [list(v) for v in colwt(2, 2, GF(3))]
        True

    """
    Kstar = K.list()[1:]
    zero = K(0)
    L = []
    for i in range(1, j + 1): # Weight i
        for s in combinations(range(j), i): # Support s
            for values in product(Kstar, repeat=i): # Nonzero entries, the last one changes
                # the fastest (as in vecwt)
                v = [zero for t in range(j)]
                for t in range(i):
                    v[s[t]] = values[t]
                L.append(v)
    return L

def fill_columns(M, comp, choices, c, L):
    r"""
    This is an auxiliary function for subspaces. It writes the columns of the matrix M in the
    positions comp[c:] in every possible way, and it appends a copy of M to L for each of
    them. The possible columns for the position comp[i] are the lists in choices[i], which
    give their first entries (their remaining entries are zero in M). The last column changes
    the fastest, as in cartesian_product.

    OUTPUT:

    None. The copies of M are appended to L.

    EXAMPLES::

        sage: M = matrix(GF(3), 1, 3)
        sage: M[0, 0] = 1
        sage: L = []
        sage: fill_columns(M, [1, 2], [[[1], [2]], [[1], [2]]], 0, L)
        sage: L
        [[1 1 1], [1 1 2], [1 2 1], [1 2 2]]
        sage: L == subspaces(1, 3, 3, GF(3))
        True

    """
    z = comp[c]
    if c == len(comp) - 1: # Last column: a copy of M for each choice
        for col in choices[c]:
            for t in range(len(col)):
                M[t, z] = col[t]
            L.append(copy(M))
    else:
        for col in choices[c]:
            for t in range(len(col)):
                M[t, z] = col[t]
            fill_columns(M, comp, choices, c + 1, L)

def subspaces(r, w, n, K):
    r"""
    Computes all the subspaces E contained in K^n with dim(E)=r and \|supp(E)\|=w.

    OUTPUT:

    A list with matrices in reduced row echelon form. The list of row spaces of
    these matrices gives all the aforementioned subspaces, without repetitions.

    EXAMPLES::

        sage: subspaces(2, 3, 4, GF(2))
        [
        [1 0 1 0]  [1 0 0 0]  [1 0 1 0]  [1 1 0 0]  [1 0 0 1]  [1 0 0 0]
        [0 1 0 0], [0 1 1 0], [0 1 1 0], [0 0 1 0], [0 1 0 0], [0 1 0 1],
        <BLANKLINE>
        [1 0 0 1]  [1 1 0 0]  [1 0 0 1]  [1 0 0 0]  [1 0 0 1]  [1 0 1 0]
        [0 1 0 1], [0 0 0 1], [0 0 1 0], [0 0 1 1], [0 0 1 1], [0 0 0 1],
        <BLANKLINE>
        [0 1 0 1]  [0 1 0 0]  [0 1 0 1]  [0 1 1 0]
        [0 0 1 0], [0 0 1 1], [0 0 1 1], [0 0 0 1]
        ]
    
    """
    if 0 <= w and (r > w or w > n):
        return []
    if r == 0:
        return [matrix(K, 0, n)] if w == 0 else []
    one = K(1)
    # The pivots and non pivots of the matrices with support range(w), which are the same
    # (in the positions of y) for every support y. We assume we have a pivot on the first
    # position, and we choose r - 1 more pivots
    patterns = []
    columns = {} # The possible non-pivot columns with j pivots to their left (only their
    # first j entries, the rest are 0)
    for s in combinations(range(1, w), r - 1):
        ss = [0] + list(s) # Pivots
        fixed = [] # Non pivots with only one possible column (q = 2, one pivot to their left)
        comp = [] # The other non pivots
        choices = []
        for z in range(w):
            if z in ss:
                continue
            j = len([p for p in ss if p < z]) # The pivots to the left of z
            if j not in columns:
                columns[j] = nonzero_columns(j, K)
            if len(columns[j]) == 1:
                fixed.append((z, columns[j][0]))
            else:
                comp.append(z)
                choices.append(columns[j])
        patterns.append((ss, fixed, comp, choices))
    L = []
    supports = combinations(range(n), w)
    # Here 1 <= r <= w <= n, otherwise combinations has raised a ValueError (as before)
    zero = matrix(K, r, n)
    for y in supports:
        for ss, fixed, comp, choices in patterns:
            M = copy(zero)
            for t in range(r): # Pivots
                M[t, y[ss[t]]] = one
            for z, col in fixed: # Written once, so the recursion depth is at most
                # log2 of the number of matrices
                for t in range(len(col)):
                    M[t, y[z]] = col[t]
            if comp:
                fill_columns(M, [y[z] for z in comp], choices, 0, L)
            else: # Only one matrix
                L.append(M)
    return L

def binary_subspaces(r, w):
    r"""
    Returns, one at a time and in the same order, the matrices of subspaces(r, w, w, GF(2)),
    that is, the binary r x w matrices in reduced row echelon form whose columns are all
    nonzero (nothing if r > w), each given by the positions of the ones in each of its rows
    (see binary_supp). This is much faster than subspaces(r, w, w, GF(2)) followed by
    nonzero_positions_in_row, since no Sage matrix is constructed. The rows are tuples, and a
    row may be shared by several matrices.

    OUTPUT:

    A generator of the matrices, each given as a tuple with the positions of the ones in each
    of its rows (as tuples).

    EXAMPLES::

        sage: list(binary_subspaces(2, 3))
        [((0, 2), (1,)), ((0,), (1, 2)), ((0, 2), (1, 2)), ((0, 1), (2,))]
        sage: [tuple(tuple(mat.nonzero_positions_in_row(i)) for i in range(2))
        ....:  for mat in subspaces(2, 3, 3, GF(2))]
        [((0, 2), (1,)), ((0,), (1, 2)), ((0, 2), (1, 2)), ((0, 1), (2,))]
        sage: len(list(binary_subspaces(3, 6))) == num_subspaces(3, 6, 6, GF(2))
        True
        sage: list(binary_subspaces(40, 40)) == [tuple((t,) for t in range(40))] # The identity
        True

    """
    if r > w:
        return
    if r == 0:
        if w == 0:
            yield ()
        return
    # The supports of the nonzero columns with zeros after the first m entries, in the order
    # of colwt(m, r, GF(2)). If r = w, the only matrix is the identity, so none of them is
    # needed (there are about 2^(r + 1) of them)
    choices = [[c for i in range(1, m + 1) for c in combinations(range(m), i)]
               for m in range(r + 1 if r < w else 0)]
    for s in combinations(range(1, w), r - 1):
        ss = (0,) + s # Pivots, as in subspaces
        comp = [] # Non pivots z, with the number m of pivots to their left
        m = 1
        for z in range(1, w):
            if m < r and z == ss[m]:
                m = m + 1
            else:
                comp.append((z, m))
        # The matrices run over the choices of the non pivot columns, with the last one changing
        # fastest. The tail is formed by the last non pivots with more than one choice, with at
        # most 1024 choices in total, but it always has the last non pivot if it has more than
        # one choice. So the tail is empty only if every non pivot has one choice, and otherwise
        # it has at least 3 choices (itemgetter with a single index would not return a tuple)
        h = len(comp)
        size = 1
        while h > 0 and comp[h - 1][1] > 1:
            size = size * len(choices[comp[h - 1][1]])
            if size > 1024 and h < len(comp):
                break
            h = h - 1
        head = comp[:h]
        tail = comp[h:]
        if not tail: # A single matrix: the non pivots are equal to the first pivot column
            yield ((0,) + tuple(z for z, m in head),) + tuple((p,) for p in s)
            continue
        # The subsets of the tail non pivots, indexed by their bits
        subsets = [()]
        for i in range(len(tail)):
            subsets = subsets + [x + (tail[i][0],) for x in subsets]
        # For each row t, the index of its subset for each choice of the tail (in order): the
        # bit i is 1 if row t has a one in the column tail[i][0]
        getters = []
        for t in range(r):
            index = [0]
            for i in range(len(tail)):
                index = [x | (1 << i) if t in c else x for x in index for c in choices[tail[i][1]]]
            getters.append(operator.itemgetter(*index))
        for head_choice in product(*[choices[m] for z, m in head]):
            # The rows with the pivots and the head non pivots. Each row starts with its pivot,
            # since its other ones are to the right, so no row needs to be sorted
            rows = [[p] for p in ss]
            for j in range(h):
                for t in head_choice[j]:
                    rows[t].append(head[j][0])
            rows = [tuple(row) for row in rows]
            # The matrices with this head: each row followed by every subset of the tail is
            # computed once, and itemgetter picks the right one for each choice of the tail
            versions = [getters[t]([rows[t] + x for x in subsets]) for t in range(r)]
            yield from zip(*versions)

def subspaces_iter(r, w, K):
    r"""
    Returns, one at a time and in the same order, the matrices of subspaces(r, w, w, K). This is
    an auxiliary function for the low memory functions, which do not store all the matrices.

    OUTPUT:

    A generator of the matrices of subspaces(r, w, w, K).

    EXAMPLES::

        sage: list(subspaces_iter(2, 3, GF(3))) == subspaces(2, 3, 3, GF(3))
        True

    """
    if r > w:
        return
    if r == 0:
        if w == 0:
            yield matrix(K, 0, 0)
        return
    standards = [standard(t, r, K) for t in range(r)] # The vectors of the pivot columns
    y = range(w) # We start with support {1,...,w}
    for s in combinations(y[1:], r - 1): # We assume we have a pivot on the first
        # position, and we choose r - 1 more pivots
        comp = [z for z in y if z not in s and z!=y[0]] # Non pivots
        ss = [y[0]] + list(s) # Pivots
        weights_columns = []
        for i in comp:
            j = 1
            while i - j not in ss:
                j = j + 1
            ind = ss.index(i - j)
            weights_columns.append(ind + 1) # The columns can have
            # different weights depending on their position relative
            # to the pivots
        # The list of all possible non-pivot columns:
        fqcols = cartesian_product([colwt(j, r, K) for j in weights_columns])
        for i in fqcols:
            # The r x w matrix with pivots in ss and non-pivot columns i
            MM = []
            for z in range(w):
                if z in ss: # Pivots
                    MM.append(standards[ss.index(z)])
                else: # Non pivots
                    MM.append(i[comp.index(z)])
            yield matrix(K, MM).transpose()

def num_subspaces(r, w, n, K):
    r"""
    Computes e_w^r, the number of subspaces E in K^n with dim(E)=r and
    \|supp(E)\|=w.

    OUTPUT:

    A non-negative integer.

    EXAMPLES::

        sage: num_subspaces(2, 3, 4, GF(2))
        16

    """
    if K not in FiniteFields():
        raise ValueError('K has to be a finite field')
    q = K.cardinality()
    s = 0
    for i in range(w - r + 1):
        s = s + (-1)**i * gaussian_binomial(w - i, r, q=q) * binomial(w, i)
    return s * binomial(n, w)
    
def wei_duality(L, n=None): 
    r"""
    When provided with L, a list with the weight hierarchy of a code C, it
    computes the GHWs of the dual via Wei duality. The optional argument n 
    is the length of the code C. If none is given, we assume the length of C
    is equal to L[-1], i.e., C is non-degenerate.

    OUTPUT:

    A list with the weight hierarchy of the dual code.

    EXAMPLES::

        sage: wei_duality([5,7,10,11,12,13,14,15])
        [7, 8, 10, 12, 13, 14, 15]

    """
    if n is None:
        n = L[-1]
    return [i for i in range(1, n + 1) if n - i + 1 not in L]
    
def _unpack_information(L, k, n):
    """Check the dimensions of the supplied generators, even when r = k."""
    _, gen, red = L
    if not gen:
        raise ValueError("L[1] must contain at least one generator matrix")
    if any(j.nrows() != k or j.ncols() != n for j in gen):
        raise Exception('The matrices in L[1] have to be k x n generator matrices of C')
    return gen, red

def GHW(C, r, L=None, verbose=False, ncpus=1):
    r"""
    Computes the rth GHW of the code C. The optional argument L is a list
    of the form [inf_sets, gen_mats, redundancy], where inf_sets is a list
    of information sets that covers {1,...,n}, gen_mats are the corresponding
    generator matrices of C that are systematic in those information sets, and
    redundancy is the list of the redundancies of the information sets. If none
    is given, we use L = information(G) for a generator matrix G of C (unless the 
    code is cyclic, in which case we use additional improvements). If we set 
    verbose=True, real time information is provided during the execution of the 
    algorithm (see the example). This function always works with C directly:
    by Wei duality, a GHW of C is determined by the largest GHWs of the dual
    code, which usually requires computing several of them. If 2k > n and
    several GHWs are needed, it is usually faster to compute the whole weight
    hierarchy (see the argument strategy of hierarchy).

    The optional argument ncpus (1 by default) is the number of processes used by the
    search: with ncpus > 1, its large steps run in parallel, in processes created with fork
    (tested on Linux and WSL). The result is the same, but with verbose=True the subspaces
    printed may differ (in a parallel step, the best subspace of each batch is printed when the
    batch finishes, if it improves the bound). Each process may end up with its own copy of the
    data of a step, so up to about ncpus + 1 copies of it may be in memory. On macOS, where
    fork is unsafe, ncpus is ignored and the search runs in a single process.

    OUTPUT:

    The value of the rth GHW of C. 

    EXAMPLES::

        sage: C = codes.BinaryReedMullerCode(1, 5)
        sage: GHW(C, 2)
        24
        sage: GHW(C, 2, verbose=True)
        Lower: 2 Upper: 28 Support: 2 Expected: 5
        Subspace with cardinality of support 24 found
        Lower: 14 Upper: 24 Support: 3 Expected: 4
        Lower: 20 Upper: 24 Support: 4 Expected: 4
        24
    
    """
    ncpus = operator.index(ncpus) # The number of processes for the search
    if ncpus < 1:
        raise Exception('ncpus has to be a positive integer')
    K = C.base_field()
    k = C.dimension()
    n = C.length()
    G = C.systematic_generator_matrix()
    nsupp = len(matrix_supp(G)) # Cardinality of the support of C
    r = operator.index(r)
    if r not in range(1, k + 1):
        raise Exception('Invalid value of r')
    if L is not None:
        gen, red = _unpack_information(L, k, n)
    if r == k: # The only k-dimensional subcode is C itself
        return nsupp
    # Only cyclic codes with non-repeated roots are considered
    cyc = is_cyclic(C) and list(G.pivots()) == srange(k)
    if L is None:
        if cyc:
            gen, red = [G], [0]
        else:
            _, gen, red = information(G)
    # Over GF(2), the rows of the matrices in L[1] are used as integers (if they are over GF(2))
    binary = K.order() == 2 and all(j.base_ring() == K for j in gen)
    if binary:
        gen_bits = [binary_rows(j) for j in gen]
    ghwlb = r
    if cyc:
        try:
            ghwlb = max(ghwlb, bch_bound(C)) 
        except Exception:
            ghwlb = ghwlb
    ghwub = nsupp - k + r # Singleton bound for C punctured on its support
    w = r
    while w <= k and ghwlb < ghwub: 
        # Computation of w0, the expected w to finish
        rm = []
        if cyc:
            w0 = w
            while ceil((w0 + 1) * n / k) < ghwub:
                w0 = w0 + 1
        else:
            w0 = w - 1
            ghwlbtemp = 0
            while ghwlbtemp < ghwub:
                ghwlbtemp = 0
                w0 = w0 + 1
                for j in range(len(gen)):
                    ghwlbtemp = ghwlbtemp + max((w0 + 1) - red[j], 0)
                    if ghwlbtemp >= ghwub:
                        if w0 == w:
                            # We store in rm the indices of the matrices that are not necessary
                            # to get ghwlb >= ghwub at the end of this iteration (if any)
                            rm = rm + srange(j + 1, len(gen))
                        break
        if verbose:
            print('Lower:', ghwlb, 'Upper:', ghwub, 'Support:', w, 'Expected:', w0)
            
        # These are the only matrices that contribute       
        gen_reduced = [gen[j] for j in range(len(gen)) if j not in rm] 
        if binary: # Over GF(2), their rows as integers (see binary_supp)
            gen_reduced = [gen_bits[j] for j in range(len(gen)) if j not in rm]
        if binary: # Over GF(2), the positions of the ones in each row (see binary_supp)
            rrefs = list(binary_subspaces(r, w))
        else: # All reduced row echelon forms in the first w columns
            rrefs = subspaces(r, w, w, K)
        ghwub = search_step(k, w, rrefs, gen_reduced, binary, ghwub, ghwlb, verbose, ncpus)
        # Lower bound calculations     
        ghwlbtemp = 0
        for j in range(len(gen_reduced)):
            if cyc:
                ghwlbtemp = ceil((w + 1) * n / k)
            else:
                ghwlbtemp = ghwlbtemp + max((w + 1) - red[j], 0)
        ghwlb = max(ghwlb, ghwlbtemp)
        w = w + 1
    return ghwub

def hierarchy(C, L=None, verbose=False, strategy='auto', ncpus=1):
    r"""
    Computes the weight hierarchy of C. The optional argument L is a list
    of the form [inf_sets, gen_mats, redundancy], where inf_sets is a list
    of information sets that covers {1,...,n}, gen_mats are the corresponding
    generator matrices of C that are systematic in those information sets, and
    redundancy is the list of the redundancies of the information sets. If none
    is given, we use L = information(G) for a generator matrix G of C (unless the 
    code is cyclic, in which case we use additional improvements). If we set 
    verbose=True, real time information is provided during the execution of the 
    algorithm (see the example).

    The optional argument strategy selects how the hierarchy is computed. Let
    s be the cardinality of the support of C (s = n if C is non-degenerate).
    With strategy='dual', we compute the hierarchy of the dual of C punctured
    on its support, which has dimension s - k, and obtain the hierarchy of C
    using Wei duality. With strategy='direct', the hierarchy is computed from
    C itself. With strategy='auto' (default), we use 'dual' if 2k > s and L is
    not given, and 'direct' otherwise. Both strategies give the same result,
    but this choice is a heuristic: the computation with the smaller dimension
    is usually faster, although not always. The argument L cannot be used with
    strategy='dual', since it refers to C and not to its dual. With the dual
    strategy, the bounds printed by verbose=True refer to the dual code.

    The optional argument ncpus (1 by default) is the number of processes used by the
    search: with ncpus > 1, its large steps run in parallel, in processes created with fork
    (tested on Linux and WSL). The result is the same, but with verbose=True the subspaces
    printed may differ (in a parallel step, the best subspace of each batch is printed when the
    batch finishes, if it improves the bound). Each process may end up with its own copy of the
    data of a step, so up to about ncpus + 1 copies of it may be in memory. On macOS, where
    fork is unsafe, ncpus is ignored and the search runs in a single process.

    OUTPUT:

    A list with the weight hierarchy of C.

    EXAMPLES::

        sage: C = codes.BinaryReedMullerCode(1, 5)
        sage: hierarchy(C)
        [16, 24, 28, 30, 31, 32]
        sage: hierarchy(C, verbose=True)
        r = 1
        Lower: 1 Upper: 27 Support: 1 Expected: 5
        Subspace with cardinality of support 16 found
        Lower: 9 Upper: 16 Support: 2 Expected: 3
        Lower: 14 Upper: 16 Support: 3 Expected: 3
        Current hierarchy: [16]
        r = 2
        Lower: 24 Upper: 28 Support: 2 Expected: 5
        Subspace with cardinality of support 24 found
        Current hierarchy: [16, 24]
        r = 3
        Lower: 28 Upper: 29 Support: 3 Expected: 5
        Subspace with cardinality of support 28 found
        Current hierarchy: [16, 24, 28]
        r = 4
        Current hierarchy: [16, 24, 28, 30]
        r = 5
        Current hierarchy: [16, 24, 28, 30, 31]
        r = 6
        Current hierarchy: [16, 24, 28, 30, 31, 32]
        [16, 24, 28, 30, 31, 32]
        sage: C = codes.BinaryReedMullerCode(2, 4) # 2k > n, so the dual code is used
        sage: hierarchy(C)
        [4, 6, 7, 8, 10, 11, 12, 13, 14, 15, 16]

    """
    ncpus = operator.index(ncpus) # The number of processes for the search
    if ncpus < 1:
        raise Exception('ncpus has to be a positive integer')
    if strategy not in ['auto', 'direct', 'dual']:
        raise Exception("strategy has to be 'auto', 'direct' or 'dual'")
    if strategy == 'dual' and L is not None:
        raise Exception("L cannot be used with strategy='dual'")
    K = C.base_field()
    q = K.cardinality()
    k = C.dimension()
    n = C.length()
    G = C.systematic_generator_matrix()
    supp = sorted(matrix_supp(G)) # Support of C
    nsupp = len(supp)
    if strategy == 'dual' or (strategy == 'auto' and L is None and 2 * k > nsupp):
        # We compute the hierarchy of the dual of C punctured on its support,
        # which has dimension nsupp - k, and then we use Wei duality
        if verbose:
            print('Computing the hierarchy of the dual of C punctured on its support, of dimension',
                  nsupp - k)
        if k == nsupp: # In this case, the dual is the zero code
            hierarchyghw = list(range(1, nsupp + 1))
        else:
            Cp = LinearCode(G.matrix_from_columns(supp))
            hierarchyghw = wei_duality(hierarchy(Cp.dual_code(), verbose=verbose,
                                                 strategy='direct', ncpus=ncpus), nsupp)
        if verbose:
            print('Hierarchy of C (by Wei duality):', hierarchyghw)
        return hierarchyghw
    # Only cyclic codes with non-repeated roots are considered
    cyc = is_cyclic(C) and list(G.pivots()) == srange(k)
    if L is None:
        if cyc:
            L = [[i + 1 for i in range(k)], [G], [0]] 
        else:
            L = information(G)
    [inf, gen, red] = L
    if k > 0 and not gen:
        raise ValueError("L[1] must contain at least one generator matrix")
    if any(j.nrows() != k or j.ncols() != n for j in gen):
        raise Exception('The matrices in L[1] have to be k x n generator matrices of C')
    # Over GF(2), the rows of the matrices in L[1] are used as integers (if they are over GF(2))
    binary = K.order() == 2 and all(j.base_ring() == K for j in gen)
    if binary:
        gen_bits = [binary_rows(j) for j in gen]
    hierarchyghw = []
    for r in range(1, k + 1):
        if verbose:
            print('r =', r)
        if r == 1:
            ghwlb = r
            if cyc:
                try:
                    ghwlb = max(ghwlb, bch_bound(C)) 
                except Exception:
                    ghwlb = ghwlb
        else:
            # (q^r - 1) d_{r-1} <= (q^r - q) d_r (Helleseth, Klove, Levenshtein and Ytrehus),
            # since each coordinate in the support of an r-dimensional subcode is outside the
            # support of exactly one of its hyperplanes. This bound is at least d_{r-1} + 1
            ghwlb = ceil((q**r - 1) * hierarchyghw[-1] / (q**r - q))
        ghwub = nsupp - k + r # Singleton bound for C punctured on its support
        w = r
        while w <= k and ghwlb < ghwub: 
            # Computation of w0, the expected w to finish
            rm = []
            if cyc:
                w0 = w
                while ceil((w0 + 1) * n / k) < ghwub:
                    w0 = w0 + 1
            else:
                w0 = w - 1
                ghwlbtemp = 0
                while ghwlbtemp < ghwub:
                    ghwlbtemp = 0
                    w0 = w0 + 1
                    for j in range(len(gen)):
                        ghwlbtemp = ghwlbtemp + max((w0 + 1) - red[j], 0)
                        if ghwlbtemp >= ghwub:
                            if w0 == w:
                                # We store in rm the indices of the matrices that are not necessary
                                # to get ghwlb >= ghwub at the end of this iteration (if any)
                                rm = rm + srange(j + 1, len(gen))
                            break
            if verbose:
                print('Lower:', ghwlb, 'Upper:', ghwub, 'Support:', w, 'Expected:', w0)
                
            # These are the only matrices that contribute       
            gen_reduced = [gen[j] for j in range(len(gen)) if j not in rm] 
            if binary: # Over GF(2), their rows as integers (see binary_supp)
                gen_reduced = [gen_bits[j] for j in range(len(gen)) if j not in rm]
            if binary: # Over GF(2), the positions of the ones in each row (see binary_supp)
                rrefs = list(binary_subspaces(r, w))
            else: # All reduced row echelon forms in the first w columns
                rrefs = subspaces(r, w, w, K)
            ghwub = search_step(k, w, rrefs, gen_reduced, binary, ghwub, ghwlb, verbose, ncpus)
            # Lower bound calculations        
            ghwlbtemp = 0
            for j in range(len(gen_reduced)):
                if cyc:
                    ghwlbtemp = ceil((w + 1) * n / k)
                else:
                    ghwlbtemp = ghwlbtemp + max((w + 1) - red[j], 0)
            ghwlb = max(ghwlbtemp, ghwlb)
            w = w + 1
        hierarchyghw.append(ghwub)
        if verbose:
            print('Current hierarchy:', hierarchyghw)
    return hierarchyghw

def RGHW(C, C2, r, L=None, verbose=False, ncpus=1):
    r"""
    Computes the rth RGHW of the code C with respect to the code C2. 
    The optional argument L is a list of the form [inf_sets, gen_mats, redundancy], 
    where inf_sets is a list of information sets for C that covers {1,...,n}, 
    gen_mats are the corresponding generator matrices of C that are systematic
    in those information sets, and redundancy is the list of the redundancies 
    of the information sets. If none is given, we use L = information(G) for a 
    generator matrix G of C (unless the code is cyclic, in which case we use 
    additional improvements). If we set verbose=True, real time information is 
    provided during the execution of the algorithm (see the example).

    The optional argument ncpus (1 by default) is the number of processes used by the
    search: with ncpus > 1, its large steps run in parallel, in processes created with fork
    (tested on Linux and WSL). The result is the same, but with verbose=True the subspaces
    printed may differ (in a parallel step, the best subspace of each batch is printed when the
    batch finishes, if it improves the bound). Each process may end up with its own copy of the
    data of a step, so up to about ncpus + 1 copies of it may be in memory. On macOS, where
    fork is unsafe, ncpus is ignored and the search runs in a single process.

    OUTPUT:

    The value of the rth RGHW of C with respect to C2. 

    EXAMPLES::

        sage: G = matrix(GF(2), [(1, 0, 0, 0, 1, 1), (0, 1, 0, 1, 1, 0), (0, 0, 1, 0, 1, 0)])
        sage: G2 = matrix(GF(2), [G[-1]])
        sage: C = LinearCode(G)
        sage: C2 = LinearCode(G2)
        sage: RGHW(C, C2, 2)
        5
        sage: RGHW(C, C2, 2, verbose=True)
        Lower: 2 Upper: 5 Support: 2 Expected: 2
        5
        sage: # Note that RGHW(C, C2, 2) can be higher than GHW(C, 2):
        sage: GHW(C, 2)
        4
    
    """
    ncpus = operator.index(ncpus) # The number of processes for the search
    if ncpus < 1:
        raise Exception('ncpus has to be a positive integer')
    K = C.base_field()
    k = C.dimension()
    n = C.length()
    G = C.systematic_generator_matrix()
    nsupp = len(matrix_supp(G)) # Cardinality of the support of C
    H = C.parity_check_matrix()
    G2 = C2.systematic_generator_matrix()
    H2 = C2.parity_check_matrix()
    k2 = C2.dimension()
    r = operator.index(r)
    if r not in range(1, k - k2 + 1):
        raise Exception('Invalid value of r')
    if not K.has_coerce_map_from(C2.base_field()): # C2 can be defined over a subfield of K
        raise Exception('C2 has to be defined over the field of C (or a subfield of it)')
    if not H * G2.transpose() == 0:
        raise Exception('C2 is not contained in C')
    elif C.dimension() == C2.dimension():
        raise Exception('C cannot be equal to C2')
    if L is not None:
        gen, red = _unpack_information(L, k, n)
    if r == k: # The only k-dimensional subcode is C itself
        return nsupp
    # Only cyclic codes with non-repeated roots are considered
    cyc = is_cyclic(C) and is_cyclic(C2) and list(G.pivots()) == srange(k)
    if L is None:
        if cyc:
            gen, red = [G], [0]
        else:
            _, gen, red = information(G)
    # Over GF(2), the rows of the matrices in L[1] are used as integers (if they are over GF(2))
    binary = K.order() == 2 and all(j.base_ring() == K for j in gen)
    if binary: # The rows of each j in gen and of j * H2^T (for the intersection with C2)
        gen_bits = [[binary_rows(j), binary_rows(j * H2.transpose())] for j in gen]
    ghwlb = r
    if cyc:
        try:
            ghwlb = max(ghwlb, bch_bound(C)) 
        except Exception:
            ghwlb = ghwlb
    ghwub = nsupp - k + r # Singleton bound for C punctured on its support
    w = r
    while w <= k and ghwlb < ghwub: 
        # Computation of w0, the expected w to finish
        rm = []
        if cyc:
            w0 = w
            while ceil((w0 + 1) * n / k) < ghwub:
                w0 = w0 + 1
        else:
            w0 = w - 1
            ghwlbtemp = 0
            while ghwlbtemp < ghwub:
                ghwlbtemp = 0
                w0 = w0 + 1
                for j in range(len(gen)):
                    ghwlbtemp = ghwlbtemp+max((w0 + 1) - red[j], 0)
                    if ghwlbtemp >= ghwub:
                        if w0 == w:
                            # We store in rm the indices of the matrices that are not necessary
                            # to get ghwlb >= ghwub at the end of this iteration (if any)
                            rm = rm + srange(j + 1, len(gen))
                        break
        if verbose:
            print('Lower:', ghwlb, 'Upper:', ghwub, 'Support:', w, 'Expected:', w0)
            
        # These are the only matrices that contribute       
        gen_reduced = [gen[j] for j in range(len(gen)) if j not in rm] 
        if binary: # Over GF(2), their rows (and those of j * H2^T) as integers
            gen_reduced = [gen_bits[j] for j in range(len(gen)) if j not in rm]
        if binary: # Over GF(2), the positions of the ones in each row (see binary_supp)
            rrefs = list(binary_subspaces(r, w))
        else: # All reduced row echelon forms in the first w columns
            rrefs = subspaces(r, w, w, K)
        ghwub = search_step(k, w, rrefs, gen_reduced, binary, ghwub, ghwlb, verbose, ncpus, H2)
        # Lower bound calculations     
        ghwlbtemp = 0
        for j in range(len(gen_reduced)):
            if cyc:
                ghwlbtemp = ceil((w + 1) * n / k)
            else:
                ghwlbtemp = ghwlbtemp + max((w + 1) - red[j], 0)
        ghwlb = max(ghwlb, ghwlbtemp)
        w = w + 1
    return ghwub

def rhierarchy(C, C2, L=None, verbose=False, ncpus=1):
    r"""
    Computes the relative weight hierarchy of the code C with respect to the code C2. 
    The optional argument L is a list of the form [inf_sets, gen_mats, redundancy], 
    where inf_sets is a list of information sets for C that covers {1,...,n}, 
    gen_mats are the corresponding generator matrices of C that are systematic
    in those information sets, and redundancy is the list of the redundancies 
    of the information sets. If none is given, we use L = information(G) for a 
    generator matrix G of C (unless the code is cyclic, in which case we use 
    additional improvements). If we set verbose=True, real time information is 
    provided during the execution of the algorithm (see the example).

    The optional argument ncpus (1 by default) is the number of processes used by the
    search: with ncpus > 1, its large steps run in parallel, in processes created with fork
    (tested on Linux and WSL). The result is the same, but with verbose=True the subspaces
    printed may differ (in a parallel step, the best subspace of each batch is printed when the
    batch finishes, if it improves the bound). Each process may end up with its own copy of the
    data of a step, so up to about ncpus + 1 copies of it may be in memory. On macOS, where
    fork is unsafe, ncpus is ignored and the search runs in a single process.

    OUTPUT:

    A list with the relative weight hierarchy of C with respect to C2.

    EXAMPLES::

        sage: G = matrix(GF(2), [(1, 0, 0, 0, 1, 1), (0, 1, 0, 1, 1, 0), (0, 0, 1, 0, 1, 0)])
        sage: G2 = matrix(GF(2), [G[-1]])
        sage: C = LinearCode(G)
        sage: C2 = LinearCode(G2)
        sage: rhierarchy(C, C2)
        [3, 5]
        sage: rhierarchy(C, C2, verbose=True)
        r = 1
        Lower: 1 Upper: 4 Support: 1 Expected: 1
        Subspace with cardinality of support 3 found
        Current hierarchy: [3]
        r = 2
        Current hierarchy: [3, 5]
        [3, 5]
    
    """
    ncpus = operator.index(ncpus) # The number of processes for the search
    if ncpus < 1:
        raise Exception('ncpus has to be a positive integer')
    K = C.base_field()
    q = K.cardinality()
    k = C.dimension()
    n = C.length()
    G = C.systematic_generator_matrix()
    nsupp = len(matrix_supp(G)) # Cardinality of the support of C
    H = C.parity_check_matrix()
    G2 = C2.systematic_generator_matrix()
    H2 = C2.parity_check_matrix()
    k2 = C2.dimension()
    if not K.has_coerce_map_from(C2.base_field()): # C2 can be defined over a subfield of K
        raise Exception('C2 has to be defined over the field of C (or a subfield of it)')
    if not H * G2.transpose() == 0:
        raise Exception('C2 is not contained in C')
    elif C.dimension() == C2.dimension():
        raise Exception('C cannot be equal to C2')
    # Only cyclic codes with non-repeated roots are considered
    cyc = is_cyclic(C) and is_cyclic(C2) and list(G.pivots()) == srange(k)
    if L is None:
        if cyc:
            L = [[i + 1 for i in range(k)], [G], [0]]
        else:
            L = information(G)
    [inf, gen, red] = L
    if k > 0 and not gen:
        raise ValueError("L[1] must contain at least one generator matrix")
    if any(j.nrows() != k or j.ncols() != n for j in gen):
        raise Exception('The matrices in L[1] have to be k x n generator matrices of C')
    # Over GF(2), the rows of the matrices in L[1] are used as integers (if they are over GF(2))
    binary = K.order() == 2 and all(j.base_ring() == K for j in gen)
    if binary: # The rows of each j in gen and of j * H2^T (for the intersection with C2)
        gen_bits = [[binary_rows(j), binary_rows(j * H2.transpose())] for j in gen]
    hierarchyrghw = []
    for r in range(1, k - k2 + 1):
        if verbose:
            print('r =', r)
        if r == 1:
            ghwlb = r
            if cyc:
                try:
                    ghwlb = max(ghwlb, bch_bound(C)) 
                except Exception:
                    ghwlb = ghwlb
        else:
            # (q^r - 1) M_{r-1} <= (q^r - q) M_r, as for the GHWs (Helleseth, Klove, Levenshtein
            # and Ytrehus), since the hyperplanes of a subcode that intersects C2 trivially also
            # intersect C2 trivially. This bound is at least M_{r-1} + 1
            ghwlb = ceil((q**r - 1) * hierarchyrghw[-1] / (q**r - q))
        ghwub = nsupp - k + r # Singleton bound for C punctured on its support
        w = r
        while w <= k and ghwlb < ghwub: 
            # Computation of w0, the expected w to finish
            rm = []
            if cyc:
                w0 = w
                while ceil((w0 + 1) * n / k) < ghwub:
                    w0 = w0 + 1
            else:
                w0 = w - 1
                ghwlbtemp = 0
                while ghwlbtemp < ghwub:
                    ghwlbtemp = 0
                    w0 = w0 + 1
                    for j in range(len(gen)):
                        ghwlbtemp = ghwlbtemp + max((w0 + 1) - red[j], 0)
                        if ghwlbtemp >= ghwub:
                            if w0 == w:
                                # We store in rm the indices of the matrices that are not necessary
                                # to get ghwlb >= ghwub at the end of this iteration (if any)
                                rm = rm + srange(j + 1, len(gen))
                            break
            if verbose:
                print('Lower:', ghwlb, 'Upper:', ghwub, 'Support:', w, 'Expected:', w0)
                
            # These are the only matrices that contribute       
            gen_reduced = [gen[j] for j in range(len(gen)) if j not in rm] 
            if binary: # Over GF(2), their rows (and those of j * H2^T) as integers
                gen_reduced = [gen_bits[j] for j in range(len(gen)) if j not in rm]
            if binary: # Over GF(2), the positions of the ones in each row (see binary_supp)
                rrefs = list(binary_subspaces(r, w))
            else: # All reduced row echelon forms in the first w columns
                rrefs = subspaces(r, w, w, K)
            ghwub = search_step(k, w, rrefs, gen_reduced, binary, ghwub, ghwlb, verbose, ncpus, H2)
            # Lower bound calculations        
            ghwlbtemp = 0
            for j in range(len(gen_reduced)):
                if cyc:
                    ghwlbtemp = ceil((w + 1) * n / k)
                else:
                    ghwlbtemp = ghwlbtemp + max((w + 1) - red[j], 0)
            ghwlb = max(ghwlbtemp, ghwlb)
            w = w + 1
        hierarchyrghw.append(ghwub)
        if verbose:
            print('Current hierarchy:', hierarchyrghw)
    return hierarchyrghw

def higher_spectrum(C, verbose=False, subspace_list=False, R=None, ncpus=1):
    r"""
    Computes the higher weight spectrum of the code C. If we set verbose=True, 
    real time information is provided during the execution of the algorithm
    (see the example). If we set subspace_list=True, the function will also
    return a dictionary 'subsp', whose keys are equal to the corresponding r,
    and whose values are dictionaries, whose keys are equal to each possible 
    cardinality of the support w, and whose values are the lists of all subcodes 
    of dimension r and cardinality of support w (given as matrices, the corresponding
    subspaces are the row spaces). In other words, subsp[r][w] is a list of the
    subspaces D in C with dim(D)=r, \|supp(D)\|=w.
    The optional parameter R allows the user to only compute the higher weight 
    spectrum for r in R. If none is given, we compute it for 1 <= r <= dim(C). 

    The optional argument ncpus (1 by default) is the number of processes used: with
    ncpus > 1 and subspace_list=False, the large steps of the computation run in parallel, in
    processes created with fork (tested on Linux and WSL). The result is the same. Each process
    may end up with its own copy of the data of a step, so up to about ncpus + 1 copies of it may
    be in memory. On macOS, where fork is unsafe, ncpus is ignored and the computation runs in a
    single process.

    OUTPUT:

    If subspace_list=False, a dictionary 'spec', whose keys are given by r, and
    whose values are dictionaries, whose keys are the possible weights w, and
    whose values are the number of subcodes D of C with dim(D)=r and \|supp(E)\|=w.
    If subspace_list=False, a list [spec, subsp], where 'spec' and 'subsp'
    are the dictionaries mentioned above. 

    EXAMPLES::

        sage: C = codes.GeneralizedReedSolomonCode(GF(7).list(), 4)
        sage: higher_spectrum(C)
        {0: {0: 1},
         1: {4: 35, 5: 63, 6: 168, 7: 134},
         2: {5: 21, 6: 357, 7: 2472},
         3: {6: 7, 7: 393},
         4: {7: 1}}
        sage: higher_spectrum(C, verbose=True) # not tested
        r = 0
        Spectrum: {0: 1}
        r = 1
        Spectrum: {4: 35, 5: 63, 6: 168, 7: 134}
        r = 2
        Spectrum: {5: 21, 6: 357, 7: 2472}
        r = 3
        Spectrum: {6: 7, 7: 393}
        r = 4
        Spectrum: {7: 1}
        {0: {0: 1},
         1: {4: 35, 5: 63, 6: 168, 7: 134},
         2: {5: 21, 6: 357, 7: 2472},
         3: {6: 7, 7: 393},
         4: {7: 1}}
        sage: higher_spectrum(C, R=[2,3]) 
        {2: {5: 21, 6: 357, 7: 2472}, 3: {6: 7, 7: 393}}
        sage: higher_spectrum(C, R=[4], subspace_list=True) 
        [{4: {7: 1}},
        {4: {7: [
        [1 0 0 0 6 3 4]
        [0 1 0 0 4 1 1]
        [0 0 1 0 1 1 4]
        [0 0 0 1 4 3 6]
        ]}}]
    
    """
    ncpus = operator.index(ncpus) # The number of processes for the search
    if ncpus < 1:
        raise Exception('ncpus has to be a positive integer')
    K = C.base_field()
    k = C.dimension()
    n = C.length()
    G = C.systematic_generator_matrix()
    spec = {} 
    if subspace_list:
        subsp = {} 
    if R is None:
        R = range(k + 1)     
    # Over GF(2), the rows of G are used as integers (unless the subspaces are stored)
    binary = K.order() == 2 and not subspace_list
    if binary:
        G_bits = binary_rows(G)
    for r in R:
        if verbose:
            print('r =', r)
        if r == 0:
            spectemp = {0: 1}
            spec.update({0: spectemp})
            if subspace_list:
                subsptemp = {0: [matrix(K, [0 for i in range(n)])]}
                subsp.update({0: subsptemp})
            if verbose:
                print('Spectrum:', spec[r]) 
            continue 
        if not binary and G.is_sparse():
            G = G.dense_matrix()
        spectemp = {}
        if subspace_list:
            subsptemp = {}
        for w in range(r, k + 1):
            if binary: # Over GF(2), the positions of the ones in each row (see binary_supp)
                rrefs = list(binary_subspaces(r, w))
            else: # All reduced row echelon forms in the first w columns
                rrefs = subspaces(r, w, w, K)
            data = G_bits if binary else G # The rows of G (as integers over GF(2))
            counts, lists = spectrum_step(k, w, rrefs, data, binary, subspace_list, ncpus)
            for key in counts:
                spectemp[key] = spectemp.get(key, 0) + counts[key]
            for key in lists:
                subsptemp.setdefault(key, []).extend(lists[key])
            if verbose:
                # Order by key
                spectemp = {k: v for k, v in sorted(spectemp.items(), key=lambda item: item[0])}
                print('Current spectrum:', spectemp, 'w =', w, end='\r') 
        spectemp = {k: v for k, v in sorted(spectemp.items(), key=lambda item: item[0])} 
        spec.update({r: spectemp})
        if subspace_list:
            subsptemp = {k: v for k, v in sorted(subsptemp.items(), key=lambda item: item[0])} 
            subsp.update({r: subsptemp})
        if verbose:
            print('Spectrum:', spec[r], ' '*100) 
    if subspace_list:
        return [spec, subsp]
    else:
        return spec
    
def rhigher_spectrum(C, C2, verbose=False, subspace_list=False, R=None, ncpus=1):
    r"""
    Computes the relative higher weight spectrum of the code C. If we set 
    verbose=True, real time information is provided during the execution of 
    the algorithm (see the example). If we set subspace_list=True, the function 
    will also return a dictionary 'subsp', whose keys are equal to the 
    corresponding r, and whose values are dictionaries, whose keys are equal to 
    each possible cardinality of the support w, and whose values are the lists of 
    all subcodes of dimension r and cardinality of support w (given as matrices, 
    the corresponding subspaces are the row spaces). In other words, subsp[r][w] 
    is a list of the subspaces D in C with dim(D)=r, \|supp(D)\|=w, and with trivial
    intersection with C2.
    The optional parameter R allows the user to only compute the relative higher weight 
    spectrum for r in R. If none is given, we compute it for 1 <= r <= dim(C)-dim(C2). 
    
    The optional argument ncpus (1 by default) is the number of processes used: with
    ncpus > 1 and subspace_list=False, the large steps of the computation run in parallel, in
    processes created with fork (tested on Linux and WSL). The result is the same. Each process
    may end up with its own copy of the data of a step, so up to about ncpus + 1 copies of it may
    be in memory. On macOS, where fork is unsafe, ncpus is ignored and the computation runs in a
    single process.

    OUTPUT:

    If subspace_list=False, a dictionary 'spec', whose keys are given by r, and
    whose values are dictionaries, whose keys are the possible weights w, and
    whose values are the number of subcodes D of C with dim(D)=r and \|supp(E)\|=w.
    If subspace_list=False, a list [spec, subsp], where 'spec' and 'subsp'
    are the dictionaries mentioned above. 

    EXAMPLES::
    
        sage: G = matrix(GF(2), [(1, 0, 0, 0, 1, 1), (0, 1, 0, 1, 1, 0), (0, 0, 1, 0, 1, 0)])
        sage: G2 = matrix(GF(2), [G[-1]])
        sage: C = LinearCode(G)
        sage: C2 = LinearCode(G2)
        sage: rhigher_spectrum(C, C2)
        {0: {0: 1}, 1: {3: 4, 4: 1, 6: 1}, 2: {5: 2, 6: 2}}
        sage: rhigher_spectrum(C, C2, verbose=True) # not tested
        r = 0
        Spectrum: {0: 1}
        r = 1
        Spectrum: {3: 4, 4: 1, 6: 1}
        r = 2
        Spectrum: {5: 2, 6: 2}
        {0: {0: 1}, 1: {3: 4, 4: 1, 6: 1}, 2: {5: 2, 6: 2}}
        sage: rhigher_spectrum(C, C2, R=[1])
        {1: {3: 4, 4: 1, 6: 1}}
        sage: rhigher_spectrum(C, C2, R=[2], subspace_list=True)
        [{2: {5: 2, 6: 2}},
        {2: {5: [
        [1 0 0 0 1 1]  [1 0 1 0 0 1]
        [0 1 0 1 1 0], [0 1 1 1 0 0]
        ],
        6: [
        [1 0 1 0 0 1]  [1 0 0 0 1 1]
        [0 1 0 1 1 0], [0 1 1 1 0 0]
        ]}}]

    """
    ncpus = operator.index(ncpus) # The number of processes for the search
    if ncpus < 1:
        raise Exception('ncpus has to be a positive integer')
    K = C.base_field()
    k = C.dimension()
    n = C.length()
    G = C.systematic_generator_matrix()
    H = C.parity_check_matrix()
    G2 = C2.systematic_generator_matrix()
    H2 = C2.parity_check_matrix()
    k2 = C2.dimension()
    if not K.has_coerce_map_from(C2.base_field()): # C2 can be defined over a subfield of K
        raise Exception('C2 has to be defined over the field of C (or a subfield of it)')
    if not H * G2.transpose() == 0:
        raise Exception('C2 is not contained in C')
    elif C.dimension() == C2.dimension():
        raise Exception('C cannot be equal to C2')
    spec = {} 
    if subspace_list:
        subsp = {} 
    if R is None:
        R = range(k - k2 + 1) 
    R = list(R) # So that the check below does not use up an iterator
    if not set(R).issubset(set(range(k - k2 + 1))):
        raise Exception('Invalid range of values for R')
        
    # Over GF(2), the rows of G and of G * H2^T are used as integers (unless the subspaces
    # are stored), see binary_supp and binary_rank
    binary = K.order() == 2 and not subspace_list
    if binary:
        G_bits = binary_rows(G)
        G_syn = binary_rows(G * H2.transpose())
    for r in R:
        if verbose:
            print('r =', r)
        if r == 0:
            spectemp = {0: 1}
            spec.update({0: spectemp})
            if subspace_list:
                subsptemp = {0: [matrix(K, [0 for i in range(n)])]}
                subsp.update({0: subsptemp})
            if verbose:
                print('Spectrum:', spec[r]) 
            continue  
        if not binary and G.is_sparse():
            G = G.dense_matrix()
        spectemp = {}
        if subspace_list:
            subsptemp = {}
        for w in range(r, k + 1):
            if binary: # Over GF(2), the positions of the ones in each row (see binary_supp)
                rrefs = list(binary_subspaces(r, w))
            else: # All reduced row echelon forms in the first w columns
                rrefs = subspaces(r, w, w, K)
            data = [G_bits, G_syn] if binary else G # Over GF(2), as integers
            counts, lists = spectrum_step(k, w, rrefs, data, binary, subspace_list, ncpus, H2)
            for key in counts:
                spectemp[key] = spectemp.get(key, 0) + counts[key]
            for key in lists:
                subsptemp.setdefault(key, []).extend(lists[key])
            if verbose:
                # Order by key
                spectemp = {k: v for k, v in sorted(spectemp.items(), key=lambda item: item[0])}
                print('Current spectrum:', spectemp, 'w =', w, end='\r') 
        spectemp = {k: v for k, v in sorted(spectemp.items(), key=lambda item: item[0])} 
        spec.update({r: spectemp})
        if subspace_list:
            subsptemp = {k: v for k, v in sorted(subsptemp.items(), key=lambda item: item[0])} 
            subsp.update({r: subsptemp})
        if verbose:
            print('Spectrum:', spec[r], ' '*100) 
    if subspace_list:
        return [spec, subsp]
    else:
        return spec
    

# Low memory functions

def GHW_low_mem(C, r, L=None, verbose=False):  
    r"""
    Computes the rth GHW of the code C. The optional argument L is a list
    of the form [inf_sets, gen_mats, redundancy], where inf_sets is a list
    of information sets that covers {1,...,n}, gen_mats are the corresponding
    generator matrices of C that are systematic in those information sets, and
    redundancy is the list of the redundancies of the information sets. If none
    is given, we use L = information(G) for a generator matrix G of C (unless the 
    code is cyclic, in which case we use additional improvements). If we set 
    verbose=True, real time information is provided during the execution of the 
    algorithm (see the example). This is a version of GHW that requires less
    memory, at the expense of speed in some cases. This function always works
    with C directly: by Wei duality, a GHW of C is determined by the largest
    GHWs of the dual code, which usually requires computing several of them.
    If 2k > n and several GHWs are needed, it is usually faster to compute the
    whole weight hierarchy (see the argument strategy of hierarchy_low_mem).

    OUTPUT:

    The value of the rth GHW of C. 

    EXAMPLES::

        sage: C = codes.BinaryReedMullerCode(1, 5)
        sage: GHW_low_mem(C, 2)
        24
        sage: GHW_low_mem(C, 2, verbose=True)
        Lower: 2 Upper: 28 Support: 2 Expected: 5
        Subspace with cardinality of support 24 found
        Lower: 14 Upper: 24 Support: 3 Expected: 4
        Lower: 20 Upper: 24 Support: 4 Expected: 4
        24
    
    """
    K = C.base_field()
    k = C.dimension()
    n = C.length()
    G = C.systematic_generator_matrix()
    nsupp = len(matrix_supp(G)) # Cardinality of the support of C
    r = operator.index(r)
    if r not in range(1, k + 1):
        raise Exception('Invalid value of r')
    if L is not None:
        gen, red = _unpack_information(L, k, n)
    if r == k: # The only k-dimensional subcode is C itself
        return nsupp
    # Only cyclic codes with non-repeated roots are considered
    cyc = is_cyclic(C) and list(G.pivots()) == srange(k)
    if L is None:
        if cyc:
            gen, red = [G], [0]
        else:
            _, gen, red = information(G)
    # Over GF(2), the rows of the matrices in L[1] are used as integers (if they are over GF(2))
    binary = K.order() == 2 and all(j.base_ring() == K for j in gen)
    if binary:
        gen_bits = [binary_rows(j) for j in gen]
    ghwlb = r
    if cyc:
        try:
            ghwlb = max(ghwlb, bch_bound(C)) 
        except Exception:
            ghwlb = ghwlb
    ghwub = nsupp - k + r # Singleton bound for C punctured on its support
    w = r
    while w <= k and ghwlb < ghwub: 
        # Computation of w0, the expected w to finish
        rm = []
        if cyc:
            w0 = w
            while ceil((w0 + 1) * n / k) < ghwub:
                w0 = w0 + 1
        else:
            w0 = w - 1
            ghwlbtemp = 0
            while ghwlbtemp < ghwub:
                ghwlbtemp = 0
                w0 = w0 + 1
                for j in range(len(gen)):
                    ghwlbtemp = ghwlbtemp + max((w0 + 1) - red[j], 0)
                    if ghwlbtemp >= ghwub:
                        if w0 == w:
                            # We store in rm the indices of the matrices that are not necessary
                            # to get ghwlb >= ghwub at the end of this iteration (if any)
                            rm = rm + srange(j + 1, len(gen))
                        break
        if verbose:
            print('Lower:', ghwlb, 'Upper:', ghwub, 'Support:', w, 'Expected:', w0)
            
        # These are the only matrices that contribute       
        gen_reduced = [gen[j] for j in range(len(gen)) if j not in rm] 
        if binary: # Over GF(2), their rows as integers (see binary_supp)
            gen_reduced = [gen_bits[j] for j in range(len(gen)) if j not in rm]
        terminate = False
        if binary: # The positions of the ones in each row (see binary_supp)
            rrefs = binary_subspaces(r, w) # One at a time
        else: # The reduced row echelon forms in the first w columns, one at a time
            rrefs = subspaces_iter(r, w, K)
        for mat in rrefs:
            for sup in combinations(range(k), w): # All possible supports of weight w
                # The matrix with the columns of mat in the positions of sup (and zero
                # elsewhere), times j, is equal to mat times the rows of j in the
                # positions of sup (all of j if w = k, so then j is not copied)
                for j in gen_reduced:
                    if binary:
                        supptemp = binary_supp(mat, j, sup)
                    else:
                        rows = j if w == k else j.matrix_from_rows(sup)
                        supptemp = len(matrix_supp(mat * rows))
                    if supptemp < ghwub:
                        ghwub = supptemp
                        if verbose:
                            print('Subspace with cardinality of support', supptemp, 'found')
                        if ghwub <= ghwlb:
                            terminate = True
                            break
                if terminate:
                    break
            if terminate:
                break
        # Lower bound calculations     
        ghwlbtemp = 0
        for j in range(len(gen_reduced)):
            if cyc:
                ghwlbtemp = ceil((w + 1) * n / k)
            else:
                ghwlbtemp = ghwlbtemp + max((w + 1) - red[j], 0)
        ghwlb = max(ghwlb, ghwlbtemp)
        w = w + 1
    return ghwub

def hierarchy_low_mem(C, L=None, verbose=False, strategy='auto'): 
    r"""
    Computes the weight hierarchy of C. The optional argument L is a list
    of the form [inf_sets, gen_mats, redundancy], where inf_sets is a list
    of information sets that covers {1,...,n}, gen_mats are the corresponding
    generator matrices of C that are systematic in those information sets, and
    redundancy is the list of the redundancies of the information sets. If none
    is given, we use L = information(G) for a generator matrix G of C (unless the 
    code is cyclic, in which case we use additional improvements). If we set 
    verbose=True, real time information is provided during the execution of the 
    algorithm (see the example). This is a version of hierarchy that requires 
    less memory, at the expense of speed in some cases.

    The optional argument strategy selects how the hierarchy is computed. Let
    s be the cardinality of the support of C (s = n if C is non-degenerate).
    With strategy='dual', we compute the hierarchy of the dual of C punctured
    on its support, which has dimension s - k, and obtain the hierarchy of C
    using Wei duality. With strategy='direct', the hierarchy is computed from
    C itself. With strategy='auto' (default), we use 'dual' if 2k > s and L is
    not given, and 'direct' otherwise. Both strategies give the same result,
    but this choice is a heuristic: the computation with the smaller dimension
    is usually faster, although not always. The argument L cannot be used with
    strategy='dual', since it refers to C and not to its dual. With the dual
    strategy, the bounds printed by verbose=True refer to the dual code.

    OUTPUT:

    A list with the weight hierarchy of C.

    EXAMPLES::

        sage: C = codes.BinaryReedMullerCode(1, 5)
        sage: hierarchy_low_mem(C)
        [16, 24, 28, 30, 31, 32]
        sage: hierarchy_low_mem(C, verbose=True)
        r = 1
        Lower: 1 Upper: 27 Support: 1 Expected: 5
        Subspace with cardinality of support 16 found
        Lower: 9 Upper: 16 Support: 2 Expected: 3
        Lower: 14 Upper: 16 Support: 3 Expected: 3
        Current hierarchy: [16]
        r = 2
        Lower: 24 Upper: 28 Support: 2 Expected: 5
        Subspace with cardinality of support 24 found
        Current hierarchy: [16, 24]
        r = 3
        Lower: 28 Upper: 29 Support: 3 Expected: 5
        Subspace with cardinality of support 28 found
        Current hierarchy: [16, 24, 28]
        r = 4
        Current hierarchy: [16, 24, 28, 30]
        r = 5
        Current hierarchy: [16, 24, 28, 30, 31]
        r = 6
        Current hierarchy: [16, 24, 28, 30, 31, 32]
        [16, 24, 28, 30, 31, 32]
        sage: C = codes.BinaryReedMullerCode(2, 4) # 2k > n, so the dual code is used
        sage: hierarchy_low_mem(C)
        [4, 6, 7, 8, 10, 11, 12, 13, 14, 15, 16]

    """
    if strategy not in ['auto', 'direct', 'dual']:
        raise Exception("strategy has to be 'auto', 'direct' or 'dual'")
    if strategy == 'dual' and L is not None:
        raise Exception("L cannot be used with strategy='dual'")
    K = C.base_field()
    q = K.cardinality()
    k = C.dimension()
    n = C.length()
    G = C.systematic_generator_matrix()
    supp = sorted(matrix_supp(G)) # Support of C
    nsupp = len(supp)
    if strategy == 'dual' or (strategy == 'auto' and L is None and 2 * k > nsupp):
        # We compute the hierarchy of the dual of C punctured on its support,
        # which has dimension nsupp - k, and then we use Wei duality
        if verbose:
            print('Computing the hierarchy of the dual of C punctured on its support, of dimension',
                  nsupp - k)
        if k == nsupp: # In this case, the dual is the zero code
            hierarchyghw = list(range(1, nsupp + 1))
        else:
            Cp = LinearCode(G.matrix_from_columns(supp))
            hierarchyghw = wei_duality(hierarchy_low_mem(Cp.dual_code(), verbose=verbose,
                                                         strategy='direct'), nsupp)
        if verbose:
            print('Hierarchy of C (by Wei duality):', hierarchyghw)
        return hierarchyghw
    # Only cyclic codes with non-repeated roots are considered
    cyc = is_cyclic(C) and list(G.pivots()) == srange(k)
    if L is None:
        if cyc:
            L = [[i + 1 for i in range(k)], [G], [0]] 
        else:
            L = information(G)
    [inf, gen, red] = L
    if k > 0 and not gen:
        raise ValueError("L[1] must contain at least one generator matrix")
    if any(j.nrows() != k or j.ncols() != n for j in gen):
        raise Exception('The matrices in L[1] have to be k x n generator matrices of C')
    # Over GF(2), the rows of the matrices in L[1] are used as integers (if they are over GF(2))
    binary = K.order() == 2 and all(j.base_ring() == K for j in gen)
    if binary:
        gen_bits = [binary_rows(j) for j in gen]
    hierarchyghw = []
    for r in range(1, k + 1):
        if verbose:
            print('r =', r)
        if r == 1:
            ghwlb = r
            if cyc:
                try:
                    ghwlb = max(ghwlb, bch_bound(C)) 
                except Exception:
                    ghwlb = ghwlb
        else:
            # (q^r - 1) d_{r-1} <= (q^r - q) d_r (Helleseth, Klove, Levenshtein and Ytrehus),
            # since each coordinate in the support of an r-dimensional subcode is outside the
            # support of exactly one of its hyperplanes. This bound is at least d_{r-1} + 1
            ghwlb = ceil((q**r - 1) * hierarchyghw[-1] / (q**r - q))
        ghwub = nsupp - k + r # Singleton bound for C punctured on its support
        w = r
        while w <= k and ghwlb < ghwub: 
            terminate = False
            # Computation of w0, the expected w to finish
            rm = []
            if cyc:
                w0 = w
                while ceil((w0 + 1) * n / k) < ghwub:
                    w0 = w0 + 1
            else:
                w0 = w - 1
                ghwlbtemp = 0
                while ghwlbtemp < ghwub:
                    ghwlbtemp = 0
                    w0 = w0 + 1
                    for j in range(len(gen)):
                        ghwlbtemp = ghwlbtemp + max((w0 + 1) - red[j], 0)
                        if ghwlbtemp >= ghwub:
                            if w0 == w:
                                # We store in rm the indices of the matrices that are not necessary
                                # to get ghwlb >= ghwub at the end of this iteration (if any)
                                rm = rm + srange(j + 1, len(gen))
                            break
            if verbose:
                print('Lower:', ghwlb, 'Upper:', ghwub, 'Support:', w, 'Expected:', w0)
                
            # These are the only matrices that contribute       
            gen_reduced = [gen[j] for j in range(len(gen)) if j not in rm] 
            if binary: # Over GF(2), their rows as integers (see binary_supp)
                gen_reduced = [gen_bits[j] for j in range(len(gen)) if j not in rm]
            terminate = False
            if binary: # The positions of the ones in each row (see binary_supp)
                rrefs = binary_subspaces(r, w) # One at a time
            else: # The reduced row echelon forms in the first w columns, one at a time
                rrefs = subspaces_iter(r, w, K)
            for mat in rrefs:
                for sup in combinations(range(k), w): # All possible supports of weight w
                    # The matrix with the columns of mat in the positions of sup (and zero
                    # elsewhere), times j, is equal to mat times the rows of j in the
                    # positions of sup (all of j if w = k, so then j is not copied)
                    for j in gen_reduced:
                        if binary:
                            supptemp = binary_supp(mat, j, sup)
                        else:
                            rows = j if w == k else j.matrix_from_rows(sup)
                            supptemp = len(matrix_supp(mat * rows))
                        if supptemp < ghwub:
                            ghwub = supptemp
                            if verbose:
                                print('Subspace with cardinality of support', supptemp, 'found')
                            if ghwub <= ghwlb:
                                terminate = True
                                break
                    if terminate:
                        break
                if terminate:
                    break

            # Lower bound calculations        
            ghwlbtemp = 0
            for j in range(len(gen_reduced)):
                if cyc:
                    ghwlbtemp = ceil((w + 1) * n / k)
                else:
                    ghwlbtemp = ghwlbtemp + max((w + 1) - red[j], 0)
            ghwlb = max(ghwlbtemp, ghwlb)
            w = w + 1
        hierarchyghw.append(ghwub)
        if verbose:
            print('Current hierarchy:', hierarchyghw)
    return hierarchyghw

def RGHW_low_mem(C, C2, r, L=None, verbose=False):
    r"""
    Computes the rth RGHW of the code C with respect to the code C2. 
    The optional argument L is a list of the form [inf_sets, gen_mats, redundancy], 
    where inf_sets is a list of information sets for C that covers {1,...,n}, 
    gen_mats are the corresponding generator matrices of C that are systematic
    in those information sets, and redundancy is the list of the redundancies 
    of the information sets. If none is given, we use L = information(G) for a 
    generator matrix G of C (unless the code is cyclic, in which case we use 
    additional improvements). If we set verbose=True, real time information is 
    provided during the execution of the algorithm (see the example). This is a 
    version of RGHW that requires less memory, at the expense of speed in some 
    cases.

    OUTPUT:

    The value of the rth RGHW of C with respect to C2. 

    EXAMPLES::

        sage: G = matrix(GF(2), [(1, 0, 0, 0, 1, 1), (0, 1, 0, 1, 1, 0), (0, 0, 1, 0, 1, 0)])
        sage: G2 = matrix(GF(2), [G[-1]])
        sage: C = LinearCode(G)
        sage: C2 = LinearCode(G2)
        sage: RGHW_low_mem(C, C2, 2)
        5
        sage: RGHW_low_mem(C, C2, 2, verbose=True)
        Lower: 2 Upper: 5 Support: 2 Expected: 2
        5
        sage: # Note that RGHW_low_mem(C, C2, 2) can be higher than GHW(C, 2):
        sage: GHW(C, 2)
        4
    
    """
    K = C.base_field()
    k = C.dimension()
    n = C.length()
    G = C.systematic_generator_matrix()
    nsupp = len(matrix_supp(G)) # Cardinality of the support of C
    H = C.parity_check_matrix()
    G2 = C2.systematic_generator_matrix()
    H2 = C2.parity_check_matrix()
    k2 = C2.dimension()
    r = operator.index(r)
    if r not in range(1, k - k2 + 1):
        raise Exception('Invalid value of r')
    if not K.has_coerce_map_from(C2.base_field()): # C2 can be defined over a subfield of K
        raise Exception('C2 has to be defined over the field of C (or a subfield of it)')
    if not H * G2.transpose() == 0:
        raise Exception('C2 is not contained in C')
    elif C.dimension() == C2.dimension():
        raise Exception('C cannot be equal to C2')
    if L is not None:
        gen, red = _unpack_information(L, k, n)
    if r == k: # The only k-dimensional subcode is C itself
        return nsupp
    # Only cyclic codes with non-repeated roots are considered
    cyc = is_cyclic(C) and is_cyclic(C2) and list(G.pivots()) == srange(k)
    if L is None:
        if cyc:
            gen, red = [G], [0]
        else:
            _, gen, red = information(G)
    # Over GF(2), the rows of the matrices in L[1] are used as integers (if they are over GF(2))
    binary = K.order() == 2 and all(j.base_ring() == K for j in gen)
    if binary: # The rows of each j in gen and of j * H2^T (for the intersection with C2)
        gen_bits = [[binary_rows(j), binary_rows(j * H2.transpose())] for j in gen]
    ghwlb = r
    if cyc:
        try:
            ghwlb = max(ghwlb, bch_bound(C)) 
        except Exception:
            ghwlb = ghwlb
    ghwub = nsupp - k + r # Singleton bound for C punctured on its support
    w = r
    while w <= k and ghwlb < ghwub: 
        # Computation of w0, the expected w to finish
        rm = []
        if cyc:
            w0 = w
            while ceil((w0 + 1) * n / k) < ghwub:
                w0 = w0 + 1
        else:
            w0 = w - 1
            ghwlbtemp = 0
            while ghwlbtemp < ghwub:
                ghwlbtemp = 0
                w0 = w0 + 1
                for j in range(len(gen)):
                    ghwlbtemp = ghwlbtemp+max((w0 + 1) - red[j], 0)
                    if ghwlbtemp >= ghwub:
                        if w0 == w:
                            # We store in rm the indices of the matrices that are not necessary
                            # to get ghwlb >= ghwub at the end of this iteration (if any)
                            rm = rm + srange(j + 1, len(gen))
                        break
        if verbose:
            print('Lower:', ghwlb, 'Upper:', ghwub, 'Support:', w, 'Expected:', w0)
            
        # These are the only matrices that contribute 
        gen_reduced = [gen[j] for j in range(len(gen)) if j not in rm] 
        if binary: # Over GF(2), their rows (and those of j * H2^T) as integers
            gen_reduced = [gen_bits[j] for j in range(len(gen)) if j not in rm]
        terminate = False
        if binary: # The positions of the ones in each row (see binary_supp)
            rrefs = binary_subspaces(r, w) # One at a time
        else: # The reduced row echelon forms in the first w columns, one at a time
            rrefs = subspaces_iter(r, w, K)
        for mat in rrefs:
            for sup in combinations(range(k), w): # All possible supports of weight w
                # The matrix with the columns of mat in the positions of sup (and zero
                # elsewhere), times j, is equal to mat times the rows of j in the
                # positions of sup (all of j if w = k, so then j is not copied)
                for j in gen_reduced:
                    if binary: # j contains the rows of j and of j * H2^T as integers
                        supptemp = binary_supp(mat, j[0], sup)
                    else:
                        rows = j if w == k else j.matrix_from_rows(sup)
                        Mtempj = mat * rows
                        supptemp = len(matrix_supp(Mtempj))
                    if supptemp < ghwub:
                        if binary:
                            interd = r - binary_rank(mat, j[1], sup)
                        else:
                            interd = r - (H2 * Mtempj.transpose()).rank()
                        if interd == 0:
                            if verbose:
                                print('Subspace with cardinality of support', supptemp, 'found')
                            ghwub = supptemp
                            if ghwub <= ghwlb:
                                terminate = True
                                break
                if terminate:
                    break
            if terminate:
                break

        # Lower bound calculations     
        ghwlbtemp = 0
        for j in range(len(gen_reduced)):
            if cyc:
                ghwlbtemp = ceil((w + 1) * n / k)
            else:
                ghwlbtemp = ghwlbtemp + max((w + 1) - red[j], 0)
        ghwlb = max(ghwlb, ghwlbtemp)
        w = w + 1
    return ghwub

def rhierarchy_low_mem(C, C2, L=None, verbose=False):  
    r"""
    Computes the relative weight hierarchy of the code C with respect to the code C2. 
    The optional argument L is a list of the form [inf_sets, gen_mats, redundancy], 
    where inf_sets is a list of information sets for C that covers {1,...,n}, 
    gen_mats are the corresponding generator matrices of C that are systematic
    in those information sets, and redundancy is the list of the redundancies 
    of the information sets. If none is given, we use L = information(G) for a 
    generator matrix G of C (unless the code is cyclic, in which case we use 
    additional improvements). If we set verbose=True, real time information is 
    provided during the execution of the algorithm (see the example). This is a 
    version of rhierarchy that requires less memory, at the expense of speed in 
    some cases.

    OUTPUT:

    A list with the relative weight hierarchy of C with respect to C2.

    EXAMPLES::

        sage: G = matrix(GF(2), [(1, 0, 0, 0, 1, 1), (0, 1, 0, 1, 1, 0), (0, 0, 1, 0, 1, 0)])
        sage: G2 = matrix(GF(2), [G[-1]])
        sage: C = LinearCode(G)
        sage: C2 = LinearCode(G2)
        sage: rhierarchy_low_mem(C, C2)
        [3, 5]
        sage: rhierarchy_low_mem(C, C2, verbose=True)
        r = 1
        Lower: 1 Upper: 4 Support: 1 Expected: 1
        Subspace with cardinality of support 3 found
        Current hierarchy: [3]
        r = 2
        Current hierarchy: [3, 5]
        [3, 5]
    
    """
    K = C.base_field()
    q = K.cardinality()
    k = C.dimension()
    n = C.length()
    G = C.systematic_generator_matrix()
    nsupp = len(matrix_supp(G)) # Cardinality of the support of C
    H = C.parity_check_matrix()
    G2 = C2.systematic_generator_matrix()
    H2 = C2.parity_check_matrix()
    k2 = C2.dimension()
    if not K.has_coerce_map_from(C2.base_field()): # C2 can be defined over a subfield of K
        raise Exception('C2 has to be defined over the field of C (or a subfield of it)')
    if not H * G2.transpose() == 0:
        raise Exception('C2 is not contained in C')
    elif C.dimension() == C2.dimension():
        raise Exception('C cannot be equal to C2')
    # Only cyclic codes with non-repeated roots are considered
    cyc = is_cyclic(C) and is_cyclic(C2) and list(G.pivots()) == srange(k)
    if L is None:
        if cyc:
            L = [[i + 1 for i in range(k)], [G], [0]]
        else:
            L = information(G)
    [inf, gen, red] = L
    if k > 0 and not gen:
        raise ValueError("L[1] must contain at least one generator matrix")
    if any(j.nrows() != k or j.ncols() != n for j in gen):
        raise Exception('The matrices in L[1] have to be k x n generator matrices of C')
    # Over GF(2), the rows of the matrices in L[1] are used as integers (if they are over GF(2))
    binary = K.order() == 2 and all(j.base_ring() == K for j in gen)
    if binary: # The rows of each j in gen and of j * H2^T (for the intersection with C2)
        gen_bits = [[binary_rows(j), binary_rows(j * H2.transpose())] for j in gen]
    hierarchyrghw = []
    for r in range(1, k - k2 + 1):
        if verbose:
            print('r =', r)
        if r == 1:
            ghwlb = r
            if cyc:
                try:
                    ghwlb = max(ghwlb, bch_bound(C)) 
                except Exception:
                    ghwlb = ghwlb
        else:
            # (q^r - 1) M_{r-1} <= (q^r - q) M_r, as for the GHWs (Helleseth, Klove, Levenshtein
            # and Ytrehus), since the hyperplanes of a subcode that intersects C2 trivially also
            # intersect C2 trivially. This bound is at least M_{r-1} + 1
            ghwlb = ceil((q**r - 1) * hierarchyrghw[-1] / (q**r - q))
        ghwub = nsupp - k + r # Singleton bound for C punctured on its support
        w = r
        while w <= k and ghwlb < ghwub: 
            # Computation of w0, the expected w to finish
            rm = []
            if cyc:
                w0 = w
                while ceil((w0 + 1) * n / k) < ghwub:
                    w0 = w0 + 1
            else:
                w0 = w - 1
                ghwlbtemp = 0
                while ghwlbtemp < ghwub:
                    ghwlbtemp = 0
                    w0 = w0 + 1
                    for j in range(len(gen)):
                        ghwlbtemp = ghwlbtemp + max((w0 + 1) - red[j], 0)
                        if ghwlbtemp >= ghwub:
                            if w0 == w:
                                # We store in rm the indices of the matrices that are not necessary
                                # to get ghwlb >= ghwub at the end of this iteration (if any)
                                rm = rm + srange(j + 1, len(gen))
                            break
            if verbose:
                print('Lower:', ghwlb, 'Upper:', ghwub, 'Support:', w, 'Expected:', w0)
                
            # These are the only matrices that contribute   
            gen_reduced = [gen[j] for j in range(len(gen)) if j not in rm] 
            if binary: # Over GF(2), their rows (and those of j * H2^T) as integers
                gen_reduced = [gen_bits[j] for j in range(len(gen)) if j not in rm]
            terminate = False
            if binary: # The positions of the ones in each row (see binary_supp)
                rrefs = binary_subspaces(r, w) # One at a time
            else: # The reduced row echelon forms in the first w columns, one at a time
                rrefs = subspaces_iter(r, w, K)
            for mat in rrefs:
                for sup in combinations(range(k), w): # All possible supports of weight w
                    # The matrix with the columns of mat in the positions of sup (and zero
                    # elsewhere), times j, is equal to mat times the rows of j in the
                    # positions of sup (all of j if w = k, so then j is not copied)
                    for j in gen_reduced:
                        if binary: # j contains the rows of j and of j * H2^T as integers
                            supptemp = binary_supp(mat, j[0], sup)
                        else:
                            rows = j if w == k else j.matrix_from_rows(sup)
                            Mtempj = mat * rows
                            supptemp = len(matrix_supp(Mtempj))
                        if supptemp < ghwub:
                            if binary:
                                interd = r - binary_rank(mat, j[1], sup)
                            else:
                                interd = r - (H2 * Mtempj.transpose()).rank()
                            if interd == 0:
                                if verbose:
                                    print('Subspace with cardinality of support', supptemp,
                                          'found')
                                ghwub = supptemp
                                if ghwub <= ghwlb:
                                    terminate = True
                                    break
                    if terminate:
                        break
                if terminate:
                    break

            # Lower bound calculations        
            ghwlbtemp = 0
            for j in range(len(gen_reduced)):
                if cyc:
                    ghwlbtemp = ceil((w + 1) * n / k)
                else:
                    ghwlbtemp = ghwlbtemp + max((w + 1) - red[j], 0)
            ghwlb = max(ghwlbtemp, ghwlb)
            w = w + 1
        hierarchyrghw.append(ghwub)
        if verbose:
            print('Current hierarchy:', hierarchyrghw)
    return hierarchyrghw

def higher_spectrum_low_mem(C, verbose=False, subspace_list=False, R=None): 
    r"""
    Computes the higher weight spectrum of the code C. If we set verbose=True, 
    real time information is provided during the execution of the algorithm
    (see the example). If we set subspace_list=True, the function will also
    return a dictionary 'subsp', whose keys are equal to the corresponding r,
    and whose values are dictionaries, whose keys are equal to each possible 
    cardinality of the support w, and whose values are the lists of all subcodes 
    of dimension r and cardinality of support w (given as matrices, the corresponding
    subspaces are the row spaces). In other words, subsp[r][w] is a list of the
    subspaces D in C with dim(D)=r, \|supp(D)\|=w.
    The optional parameter R allows the user to only compute the higher weight 
    spectrum for r in R. If none is given, we compute it for 1 <= r <= dim(C). 
    This is a version of higher_spectrum that requires less memory, at the expense 
    of speed in some cases.

    OUTPUT:

    If subspace_list=False, a dictionary 'spec', whose keys are given by r, and
    whose values are dictionaries, whose keys are the possible weights w, and
    whose values are the number of subcodes D of C with dim(D)=r and \|supp(E)\|=w.
    If subspace_list=False, a list [spec, subsp], where 'spec' and 'subsp'
    are the dictionaries mentioned above. 

    EXAMPLES::

        sage: C = codes.GeneralizedReedSolomonCode(GF(7).list(), 4)
        sage: higher_spectrum_low_mem(C)
        {0: {0: 1},
         1: {4: 35, 5: 63, 6: 168, 7: 134},
         2: {5: 21, 6: 357, 7: 2472},
         3: {6: 7, 7: 393},
         4: {7: 1}}
        sage: higher_spectrum_low_mem(C, verbose=True) # not tested
        r = 0
        Spectrum: {0: 1}
        r = 1
        Spectrum: {4: 35, 5: 63, 6: 168, 7: 134}
        r = 2
        Spectrum: {5: 21, 6: 357, 7: 2472}
        r = 3
        Spectrum: {6: 7, 7: 393}
        r = 4
        Spectrum: {7: 1}
        {0: {0: 1},
         1: {4: 35, 5: 63, 6: 168, 7: 134},
         2: {5: 21, 6: 357, 7: 2472},
         3: {6: 7, 7: 393},
         4: {7: 1}}
        sage: higher_spectrum_low_mem(C, R=[2,3]) 
        {2: {5: 21, 6: 357, 7: 2472}, 3: {6: 7, 7: 393}}
        sage: higher_spectrum_low_mem(C, R=[4], subspace_list=True) 
        [{4: {7: 1}},
        {4: {7: [
        [1 0 0 0 6 3 4]
        [0 1 0 0 4 1 1]
        [0 0 1 0 1 1 4]
        [0 0 0 1 4 3 6]
        ]}}]
    
    """
    K = C.base_field()
    k = C.dimension()
    n = C.length()
    G = C.systematic_generator_matrix()
    spec = {} 
    if subspace_list:
        subsp = {} 
    if R is None:
        R = range(k + 1)     
    # Over GF(2), the rows of G are used as integers (unless the subspaces are stored)
    binary = K.order() == 2 and not subspace_list
    if binary:
        G_bits = binary_rows(G)
    for r in R:
        if verbose:
            print('r =', r)
        if r == 0:
            spectemp = {0: 1}
            spec.update({0: spectemp})
            if subspace_list:
                subsptemp = {0: [matrix(K, [0 for i in range(n)])]}
                subsp.update({0: subsptemp})
            if verbose:
                print('Spectrum:', spec[r]) 
            continue 
        if not binary and G.is_sparse():
            G = G.dense_matrix()
        spectemp = {}
        if subspace_list:
            subsptemp = {}
        for w in range(r, k + 1):
            if binary: # The positions of the ones in each row (see binary_supp)
                rrefs = binary_subspaces(r, w) # One at a time
            else: # The reduced row echelon forms in the first w columns, one at a time
                rrefs = subspaces_iter(r, w, K)
            for mat in rrefs:
                for sup in combinations(range(k), w): # All possible supports of weight w
                    # The matrix with the columns of mat in the positions of sup (and zero
                    # elsewhere), times G, is equal to mat times the rows of G in the
                    # positions of sup (all of G if w = k, so then G is not copied)
                    if binary:
                        supptemp = binary_supp(mat, G_bits, sup)
                    else:
                        rows = G if w == k else G.matrix_from_rows(sup)
                        Mtemp = mat * rows
                        supptemp = len(matrix_supp(Mtemp))
                    spectemp[supptemp] = spectemp.get(supptemp, 0) + 1
                    if subspace_list:
                        subsptemp.setdefault(supptemp, []).append(Mtemp)
            if verbose:
                # Order by key
                spectemp = {k: v for k, v in sorted(spectemp.items(), key=lambda item: item[0])}
                print('Current spectrum:', spectemp, 'w =', w, end='\r') 
        spectemp = {k: v for k, v in sorted(spectemp.items(), key=lambda item: item[0])} 
        spec.update({r: spectemp})
        if subspace_list:
            subsptemp = {k: v for k, v in sorted(subsptemp.items(), key=lambda item: item[0])} 
            subsp.update({r: subsptemp})
        if verbose:
            print('Spectrum:',spec[r], ' '*100) 
    if subspace_list:
        return [spec, subsp]
    else:
        return spec
    
def rhigher_spectrum_low_mem(C, C2, verbose=False, subspace_list=False, R=None): 
    r"""
    Computes the relative higher weight spectrum of the code C. If we set 
    verbose=True, real time information is provided during the execution of 
    the algorithm (see the example). If we set subspace_list=True, the function 
    will also return a dictionary 'subsp', whose keys are equal to the 
    corresponding r, and whose values are dictionaries, whose keys are equal to 
    each possible cardinality of the support w, and whose values are the lists of 
    all subcodes of dimension r and cardinality of support w (given as matrices, 
    the corresponding subspaces are the row spaces). In other words, subsp[r][w] 
    is a list of the subspaces D in C with dim(D)=r, \|supp(D)\|=w, and with trivial
    intersection with C2.
    The optional parameter R allows the user to only compute the relative higher weight 
    spectrum for r in R. If none is given, we compute it for 1 <= r <= dim(C)-dim(C2). 
    This is a version of rhigher_spectrum that requires less memory, at the expense 
    of speed in some cases.

    OUTPUT:

    If subspace_list=False, a dictionary 'spec', whose keys are given by r, and
    whose values are dictionaries, whose keys are the possible weights w, and
    whose values are the number of subcodes D of C with dim(D)=r and \|supp(E)\|=w.
    If subspace_list=False, a list [spec, subsp], where 'spec' and 'subsp'
    are the dictionaries mentioned above. 

    EXAMPLES::
    
        sage: G = matrix(GF(2), [(1, 0, 0, 0, 1, 1), (0, 1, 0, 1, 1, 0), (0, 0, 1, 0, 1, 0)])
        sage: G2 = matrix(GF(2), [G[-1]])
        sage: C = LinearCode(G)
        sage: C2 = LinearCode(G2)
        sage: rhigher_spectrum_low_mem(C, C2)
        {0: {0: 1}, 1: {3: 4, 4: 1, 6: 1}, 2: {5: 2, 6: 2}}
        sage: rhigher_spectrum_low_mem(C, C2, verbose=True) # not tested
        r = 0
        Spectrum: {0: 1}
        r = 1
        Spectrum: {3: 4, 4: 1, 6: 1}
        r = 2
        Spectrum: {5: 2, 6: 2}
        {0: {0: 1}, 1: {3: 4, 4: 1, 6: 1}, 2: {5: 2, 6: 2}}
        sage: rhigher_spectrum_low_mem(C, C2, R=[1])
        {1: {3: 4, 4: 1, 6: 1}}
        sage: rhigher_spectrum_low_mem(C, C2, R=[2], subspace_list=True)
        [{2: {5: 2, 6: 2}},
        {2: {5: [
        [1 0 0 0 1 1]  [1 0 1 0 0 1]
        [0 1 0 1 1 0], [0 1 1 1 0 0]
        ],
        6: [
        [1 0 1 0 0 1]  [1 0 0 0 1 1]
        [0 1 0 1 1 0], [0 1 1 1 0 0]
        ]}}]

    """
    K = C.base_field()
    k = C.dimension()
    n = C.length()
    G = C.systematic_generator_matrix()
    H = C.parity_check_matrix()
    G2 = C2.systematic_generator_matrix()
    H2 = C2.parity_check_matrix()
    k2 = C2.dimension()
    if not K.has_coerce_map_from(C2.base_field()): # C2 can be defined over a subfield of K
        raise Exception('C2 has to be defined over the field of C (or a subfield of it)')
    if not H * G2.transpose() == 0:
        raise Exception('C2 is not contained in C')
    elif C.dimension() == C2.dimension():
        raise Exception('C cannot be equal to C2')
    spec = {} 
    if subspace_list:
        subsp = {} 
    if R is None:
        R = range(k - k2 + 1) 
    R = list(R) # So that the check below does not use up an iterator
    if not set(R).issubset(set(range(k - k2 + 1))):
        raise Exception('Invalid range of values for R')
        
    # Over GF(2), the rows of G and of G * H2^T are used as integers (unless the subspaces
    # are stored), see binary_supp and binary_rank
    binary = K.order() == 2 and not subspace_list
    if binary:
        G_bits = binary_rows(G)
        G_syn = binary_rows(G * H2.transpose())
    for r in R:
        if verbose:
            print('r =', r)
        if r == 0:
            spectemp = {0: 1}
            spec.update({0: spectemp})
            if subspace_list:
                subsptemp = {0: [matrix(K, [0 for i in range(n)])]}
                subsp.update({0: subsptemp})
            if verbose:
                print('Spectrum:', spec[r]) 
            continue  
        if not binary and G.is_sparse():
            G = G.dense_matrix()
        spectemp = {}
        if subspace_list:
            subsptemp = {}
        for w in range(r, k + 1):
            if binary: # The positions of the ones in each row (see binary_supp)
                rrefs = binary_subspaces(r, w) # One at a time
            else: # The reduced row echelon forms in the first w columns, one at a time
                rrefs = subspaces_iter(r, w, K)
            for mat in rrefs:
                for sup in combinations(range(k), w): # All possible supports of weight w
                    # The matrix with the columns of mat in the positions of sup (and zero
                    # elsewhere), times G, is equal to mat times the rows of G in the
                    # positions of sup (all of G if w = k, so then G is not copied)
                    if binary:
                        interd = r - binary_rank(mat, G_syn, sup)
                    else:
                        rows = G if w == k else G.matrix_from_rows(sup)
                        Mtemp = mat * rows
                        interd = r - (H2 * Mtemp.transpose()).rank()
                    if interd == 0:
                        if binary:
                            supptemp = binary_supp(mat, G_bits, sup)
                        else:
                            supptemp = len(matrix_supp(Mtemp))
                        spectemp[supptemp] = spectemp.get(supptemp, 0) + 1
                        if subspace_list:
                            subsptemp.setdefault(supptemp, []).append(Mtemp)
            if verbose:
                # Order by key
                spectemp = {k: v for k, v in sorted(spectemp.items(), key=lambda item: item[0])}
                print('Current spectrum:', spectemp, 'w =', w, end='\r') 
        spectemp = {k: v for k, v in sorted(spectemp.items(), key=lambda item: item[0])} 
        spec.update({r: spectemp})
        if subspace_list:
            subsptemp = {k: v for k, v in sorted(subsptemp.items(), key=lambda item: item[0])} 
            subsp.update({r: subsptemp})
        if verbose:
            print('Spectrum:',spec[r], ' '*100) 
    if subspace_list:
        return [spec, subsp]
    else:
        return spec