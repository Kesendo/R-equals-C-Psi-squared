using System.Numerics;
using System.Runtime.InteropServices;

namespace RCPsiSquared.Core.Numerics;

/// <summary>
/// Direct LAPACK P/Invoke with pinned arrays to bypass the .NET 2GB marshaling limit.
/// LP64 (int32) for N≤7, ILP64 (int64) for N=8+ where n² overflows int.MaxValue.
/// Fallback chain for zgeev_: libMathNetNumericsMKL → mkl_rt.2 → libopenblas.
/// </summary>
public static class MklDirect
{
    // Threshold: n*n > int.MaxValue requires ILP64. sqrt(2^31-1) ≈ 46340.
    private const int Ilp64Threshold = 46340;

    private enum ZgeevBackend { Unknown, MathNet, MklRt, OpenBlas }
    private static ZgeevBackend _resolvedBackend = ZgeevBackend.Unknown;
    private static bool _threadsConfigured;
    private static readonly object ThreadsGate = new();

    // --- MathNet wrapper (computes eigenvectors, needs 3x memory) ---
    [DllImport("libMathNetNumericsMKL", CallingConvention = CallingConvention.Cdecl, ExactSpelling = true)]
    private static extern unsafe int z_eigen(
        [MarshalAs(UnmanagedType.Bool)] bool isSymmetric,
        int n,
        Complex* a,
        Complex* vectors,
        Complex* values,
        Complex* d);

    // ========== LP64 backends (int32 parameters, for n ≤ 46340) ==========

    [DllImport("libMathNetNumericsMKL", CallingConvention = CallingConvention.Cdecl,
        EntryPoint = "zgeev_", ExactSpelling = true)]
    private static extern unsafe void zgeev_mathnet(
        byte* jobvl, byte* jobvr, int* n,
        Complex* a, int* lda, Complex* w,
        Complex* vl, int* ldvl, Complex* vr, int* ldvr,
        Complex* work, int* lwork, double* rwork, int* info);

    [DllImport("mkl_rt.2", CallingConvention = CallingConvention.Cdecl,
        EntryPoint = "zgeev_", ExactSpelling = true)]
    private static extern unsafe void zgeev_mkl(
        byte* jobvl, byte* jobvr, int* n,
        Complex* a, int* lda, Complex* w,
        Complex* vl, int* ldvl, Complex* vr, int* ldvr,
        Complex* work, int* lwork, double* rwork, int* info);

    [DllImport("libopenblas", CallingConvention = CallingConvention.Cdecl,
        EntryPoint = "zgeev_", ExactSpelling = true)]
    private static extern unsafe void zgeev_openblas(
        byte* jobvl, byte* jobvr, int* n,
        Complex* a, int* lda, Complex* w,
        Complex* vl, int* ldvl, Complex* vr, int* ldvr,
        Complex* work, int* lwork, double* rwork, int* info);

    // zgesv: solve A x = b via LU factorization (LP64)
    [DllImport("libopenblas", CallingConvention = CallingConvention.Cdecl,
        EntryPoint = "zgesv_", ExactSpelling = true)]
    private static extern unsafe void zgesv_openblas(
        int* n, int* nrhs, Complex* a, int* lda,
        int* ipiv, Complex* b, int* ldb, int* info);

    // zgetrf: LU factorization (LP64). zgetrs: solve using the LU factors (LP64).
    [DllImport("libopenblas", CallingConvention = CallingConvention.Cdecl,
        EntryPoint = "zgetrf_", ExactSpelling = true)]
    private static extern unsafe void zgetrf_openblas(
        int* m, int* n, Complex* a, int* lda, int* ipiv, int* info);

    [DllImport("libopenblas", CallingConvention = CallingConvention.Cdecl,
        EntryPoint = "zgetrs_", ExactSpelling = true)]
    private static extern unsafe void zgetrs_openblas(
        byte* trans, int* n, int* nrhs, Complex* a, int* lda,
        int* ipiv, Complex* b, int* ldb, int* info);

    // zgbtrf: LU factorization of a band matrix (LP64). zgbtrs: solve using its factors (LP64).
    [DllImport("libopenblas", CallingConvention = CallingConvention.Cdecl,
        EntryPoint = "zgbtrf_", ExactSpelling = true)]
    private static extern unsafe void zgbtrf_openblas(
        int* m, int* n, int* kl, int* ku, Complex* ab, int* ldab, int* ipiv, int* info);

    [DllImport("libopenblas", CallingConvention = CallingConvention.Cdecl,
        EntryPoint = "zgbtrs_", ExactSpelling = true)]
    private static extern unsafe void zgbtrs_openblas(
        byte* trans, int* n, int* kl, int* ku, int* nrhs, Complex* ab, int* ldab,
        int* ipiv, Complex* b, int* ldb, int* info);

    // zgemm: C = alpha·op(A)·op(B) + beta·C (LP64, column-major).
    [DllImport("libopenblas", CallingConvention = CallingConvention.Cdecl,
        EntryPoint = "zgemm_", ExactSpelling = true)]
    private static extern unsafe void zgemm_openblas(
        byte* transa, byte* transb, int* m, int* n, int* k,
        Complex* alpha, Complex* a, int* lda, Complex* b, int* ldb,
        Complex* beta, Complex* c, int* ldc);

    // ========== OpenBLAS threading control ==========
    // Both LP64 and ILP64 builds need their own thread config.

    [DllImport("libopenblas", CallingConvention = CallingConvention.Cdecl,
        EntryPoint = "openblas_set_num_threads")]
    private static extern void openblas_set_num_threads_lp64(int num_threads);

    [DllImport("libopenblas", CallingConvention = CallingConvention.Cdecl,
        EntryPoint = "openblas_get_num_threads")]
    private static extern int openblas_get_num_threads_lp64();

    [DllImport("libopenblas64", CallingConvention = CallingConvention.Cdecl)]
    private static extern void openblas_set_num_threads(int num_threads);

    [DllImport("libopenblas64", CallingConvention = CallingConvention.Cdecl)]
    private static extern int openblas_get_num_threads();

    /// <summary>
    /// Configure threading for BOTH OpenBLAS builds (LP64 + ILP64).
    /// </summary>
    public static void ConfigureThreads(int numThreads, Action<string>? log = null)
    {
        lock (ThreadsGate) ConfigureThreadsLocked(numThreads, log);
    }

    private static void ConfigureThreadsLocked(int numThreads, Action<string>? log)
    {
        // LP64 (libopenblas) - used by N<=7 eigendecomposition
        try
        {
            openblas_set_num_threads_lp64(numThreads);
            int actual = openblas_get_num_threads_lp64();
            log?.Invoke($"OpenBLAS LP64 threads: requested={numThreads}, actual={actual}");
        }
        catch (Exception ex) when (ex is DllNotFoundException or EntryPointNotFoundException)
        {
            log?.Invoke($"OpenBLAS LP64 thread config skipped ({ex.GetType().Name})");
        }

        // ILP64 (libopenblas64) - used by N=8
        try
        {
            openblas_set_num_threads(numThreads);
            int actual = openblas_get_num_threads();
            log?.Invoke($"OpenBLAS ILP64 threads: requested={numThreads}, actual={actual}");
        }
        catch (Exception ex) when (ex is DllNotFoundException or EntryPointNotFoundException)
        {
            log?.Invoke($"OpenBLAS ILP64 thread config skipped ({ex.GetType().Name})");
        }

        // An explicit setting stands: the lazy default below must not overwrite it on the first
        // LAPACK call.
        Volatile.Write(ref _threadsConfigured, true);
    }

    /// <summary>The thread count OpenBLAS runs on until someone sets another. All cores is the wrong number for the
    /// solves done here (24 cores, 8 performance and 16 efficiency; random dense matrices, one timing each,
    /// 2026-12-31): complex eigenvalues of 800 rows took 0.57 s on one thread and 0.60 s on four, of 2000 rows 5.7 and
    /// 3.2 s; real ones of 2000 rows 1.8, 1.3, and 5.2 s on 24; the LU factors of 800 rows 27, 15 and 337 ms, of 4000
    /// rows 2.7, 0.75 and 1.3 s. Many small solves side by side want one thread each: a lease
    /// (<see cref="BlockSpectrum.BlockSolveParallelism.LeaseSolveThreads"/>) sets that; large LU factorizations want
    /// many, and <see cref="LuFactorizeRaw"/> takes a lease for them itself.
    ///
    /// <para>Apart from those leases the number does not follow the size of a solve, because it is one number for the
    /// whole process: moved for one solve, it moves under the others that are running. Their answers stay right (within 4e-13 of the
    /// reference in 3600 solves up to 1500 rows) and stop repeating: ten solves of one matrix gave ten different last
    /// digits and orders, where a fixed count gave the same bits ten times, side by side with other solves
    /// too.</para></summary>
    internal static int DefaultThreads => Math.Min(4, Environment.ProcessorCount);

    /// <summary>Lazily set OpenBLAS to <see cref="DefaultThreads"/>, once: on the first zgeev, zgemm or
    /// LU factorisation through this class or the first <see cref="CurrentThreads"/>, unless
    /// <see cref="ConfigureThreads"/> came first. Callers in Core have no startup hook, so this
    /// keeps the direct-LAPACK path off OpenBLAS's own default. The check and the setting share
    /// one lock with <see cref="ConfigureThreads"/>, so a first call on one thread cannot
    /// overwrite a count another thread set meanwhile. No-op for the MKL backends (their
    /// threading is governed separately) and harmless if libopenblas is absent. The threads
    /// serve zgeev's BLAS calls; how much they buy is measured in
    /// <see cref="BlockSpectrum.BlockSolveParallelism"/>.</summary>
    private static void EnsureThreadsConfigured()
    {
        if (Volatile.Read(ref _threadsConfigured)) return;
        lock (ThreadsGate)
        {
            if (_threadsConfigured) return;
            ConfigureThreadsLocked(DefaultThreads, null);
        }
    }

    /// <summary>The thread count of the LP64 OpenBLAS build, with the lazy default applied first
    /// (<see cref="ConfigureThreads"/> keeps both builds equal); null when libopenblas is
    /// absent.</summary>
    internal static int? CurrentThreads()
    {
        EnsureThreadsConfigured();
        try { return openblas_get_num_threads_lp64(); }
        catch (Exception ex) when (ex is DllNotFoundException or EntryPointNotFoundException) { return null; }
    }

    // ========== ILP64 backend (int64 parameters, for n > 46340) ==========

    [DllImport("libopenblas64", CallingConvention = CallingConvention.Cdecl,
        EntryPoint = "zgeev_", ExactSpelling = true)]
    private static extern unsafe void zgeev_openblas64(
        byte* jobvl, byte* jobvr, long* n,
        Complex* a, long* lda, Complex* w,
        Complex* vl, long* ldvl, Complex* vr, long* ldvr,
        Complex* work, long* lwork, double* rwork, long* info);

    // ========== Real nonsymmetric eigenvalues: dgeev, OpenBLAS LP64 and ILP64 ==========

    [DllImport("libopenblas", CallingConvention = CallingConvention.Cdecl,
        EntryPoint = "dgeev_", ExactSpelling = true)]
    private static extern unsafe void dgeev_openblas(
        byte* jobvl, byte* jobvr, int* n, double* a, int* lda, double* wr, double* wi,
        double* vl, int* ldvl, double* vr, int* ldvr, double* work, int* lwork, int* info);

    [DllImport("libopenblas64", CallingConvention = CallingConvention.Cdecl,
        EntryPoint = "dgeev_", ExactSpelling = true)]
    private static extern unsafe void dgeev_openblas64(
        byte* jobvl, byte* jobvr, long* n, double* a, long* lda, double* wr, double* wi,
        double* vl, long* ldvl, double* vr, long* ldvr, double* work, long* lwork, long* info);

    /// <summary>Eigenvalues ONLY of a real n × n matrix in native memory, column-major: dgeev with
    /// jobvl = jobvr = 'N' through OpenBLAS only (no MKL chain as for zgeev), the LP64 build up to <see cref="Ilp64Threshold"/> rows and
    /// the ILP64 build above (or always, with <paramref name="forceIlp64"/>, for the tests). The matrix
    /// is destroyed. Complex eigenvalues come in conjugate pairs, as dgeev returns them.</summary>
    public static unsafe Complex[] RealEigenvaluesOnlyNative(IntPtr matrixPtr, int n, bool forceIlp64 = false)
    {
        if (n < 0) throw new ArgumentOutOfRangeException(nameof(n), n, "n must be non-negative.");
        if (n == 0) return Array.Empty<Complex>();
        EnsureThreadsConfigured();
        var wr = new double[n];
        var wi = new double[n];
        var pA = (double*)matrixPtr;
        byte jobN = (byte)'N';
        double dummy = 0, query = 0;
        if (forceIlp64 || n > Ilp64Threshold)
        {
            long n64 = n, one = 1, lwork = -1, info = 0;
            fixed (double* pWr = wr, pWi = wi)
            {
                dgeev_openblas64(&jobN, &jobN, &n64, pA, &n64, pWr, pWi, &dummy, &one, &dummy, &one, &query, &lwork, &info);
                if (info != 0) throw new InvalidOperationException($"dgeev ILP64 workspace query failed: info={info}");
                lwork = Math.Max((long)query, 4L * n);
                var work = new double[lwork];
                fixed (double* pWork = work)
                    dgeev_openblas64(&jobN, &jobN, &n64, pA, &n64, pWr, pWi, &dummy, &one, &dummy, &one, pWork, &lwork, &info);
                if (info != 0) throw new InvalidOperationException($"dgeev ILP64 failed: info={info}");
            }
        }
        else
        {
            int n32 = n, one = 1, lwork = -1, info = 0;
            fixed (double* pWr = wr, pWi = wi)
            {
                dgeev_openblas(&jobN, &jobN, &n32, pA, &n32, pWr, pWi, &dummy, &one, &dummy, &one, &query, &lwork, &info);
                if (info != 0) throw new InvalidOperationException($"dgeev LP64 workspace query failed: info={info}");
                lwork = Math.Max((int)query, 4 * n);
                var work = new double[lwork];
                fixed (double* pWork = work)
                    dgeev_openblas(&jobN, &jobN, &n32, pA, &n32, pWr, pWi, &dummy, &one, &dummy, &one, pWork, &lwork, &info);
                if (info != 0) throw new InvalidOperationException($"dgeev LP64 failed: info={info}");
            }
        }
        var values = new Complex[n];
        for (int i = 0; i < n; i++) values[i] = new Complex(wr[i], wi[i]);
        return values;
    }

    // ========== LP64 dispatch (unchanged from before) ==========

    private static unsafe void CallZgeev(
        byte* jobvl, byte* jobvr, int* n,
        Complex* a, int* lda, Complex* w,
        Complex* vl, int* ldvl, Complex* vr, int* ldvr,
        Complex* work, int* lwork, double* rwork, int* info,
        Action<string>? log)
    {
        EnsureThreadsConfigured();
        if (_resolvedBackend != ZgeevBackend.Unknown)
        {
            DispatchZgeev(_resolvedBackend, jobvl, jobvr, n, a, lda, w, vl, ldvl, vr, ldvr, work, lwork, rwork, info);
            return;
        }

        try
        {
            zgeev_mathnet(jobvl, jobvr, n, a, lda, w, vl, ldvl, vr, ldvr, work, lwork, rwork, info);
            _resolvedBackend = ZgeevBackend.MathNet;
            log?.Invoke("zgeev_ backend: libMathNetNumericsMKL");
            return;
        }
        catch (EntryPointNotFoundException) { log?.Invoke("zgeev_ not in libMathNetNumericsMKL"); }
        catch (DllNotFoundException) { log?.Invoke("libMathNetNumericsMKL not found"); }

        try
        {
            zgeev_mkl(jobvl, jobvr, n, a, lda, w, vl, ldvl, vr, ldvr, work, lwork, rwork, info);
            _resolvedBackend = ZgeevBackend.MklRt;
            log?.Invoke("zgeev_ backend: mkl_rt.2");
            return;
        }
        catch (EntryPointNotFoundException) { log?.Invoke("zgeev_ not in mkl_rt.2"); }
        catch (DllNotFoundException) { log?.Invoke("mkl_rt.2 not found"); }

        try
        {
            zgeev_openblas(jobvl, jobvr, n, a, lda, w, vl, ldvl, vr, ldvr, work, lwork, rwork, info);
            _resolvedBackend = ZgeevBackend.OpenBlas;
            log?.Invoke("zgeev_ backend: libopenblas (OpenBLAS LP64)");
            return;
        }
        catch (EntryPointNotFoundException) { log?.Invoke("zgeev_ not in libopenblas"); }
        catch (DllNotFoundException) { log?.Invoke("libopenblas not found"); }

        throw new InvalidOperationException(
            "Cannot find LAPACK zgeev_ in any available library. " +
            "Tried: libMathNetNumericsMKL, mkl_rt.2, libopenblas.");
    }

    private static unsafe void DispatchZgeev(ZgeevBackend backend,
        byte* jobvl, byte* jobvr, int* n,
        Complex* a, int* lda, Complex* w,
        Complex* vl, int* ldvl, Complex* vr, int* ldvr,
        Complex* work, int* lwork, double* rwork, int* info)
    {
        switch (backend)
        {
            case ZgeevBackend.MathNet:
                zgeev_mathnet(jobvl, jobvr, n, a, lda, w, vl, ldvl, vr, ldvr, work, lwork, rwork, info);
                break;
            case ZgeevBackend.MklRt:
                zgeev_mkl(jobvl, jobvr, n, a, lda, w, vl, ldvl, vr, ldvr, work, lwork, rwork, info);
                break;
            case ZgeevBackend.OpenBlas:
                zgeev_openblas(jobvl, jobvr, n, a, lda, w, vl, ldvl, vr, ldvr, work, lwork, rwork, info);
                break;
            default:
                throw new InvalidOperationException($"Unknown zgeev backend: {backend}");
        }
    }

    // ========== Public API ==========

    /// <summary>
    /// C = A·B for square column-major n × n Complex[] arrays through OpenBLAS zgemm (LP64), so
    /// that products above MathNet's marshalling ceiling stay on managed arrays. A managed array
    /// holds at most about 2³¹ entries, so n stays within LP64's n² ≤ int.MaxValue by itself.
    /// A and B are left unchanged.
    /// </summary>
    public static unsafe Complex[] MultiplySquareRaw(Complex[] a, Complex[] b, int n)
    {
        if (a is null) throw new ArgumentNullException(nameof(a));
        if (b is null) throw new ArgumentNullException(nameof(b));
        long len = (long)n * n;
        if (n <= 0 || a.LongLength != len || b.LongLength != len)
            throw new ArgumentException($"A and B must both hold n·n = {len} entries for n = {n}.");
        EnsureThreadsConfigured();
        var c = new Complex[len];
        byte trans = (byte)'N';
        Complex alpha = Complex.One, beta = Complex.Zero;
        int ld = n;
        fixed (Complex* pA = a)
        fixed (Complex* pB = b)
        fixed (Complex* pC = c)
        {
            zgemm_openblas(&trans, &trans, &n, &n, &n, &alpha, pA, &ld, pB, &ld, &beta, pC, &ld);
        }
        return c;
    }

    /// <summary>
    /// Eigenvalues WITH eigenvectors from column-major Complex[] array.
    /// Uses MathNet z_eigen wrapper. Needs 3 × n×n arrays.
    /// Good for N ≤ 7.
    /// </summary>
    public static unsafe Complex[] EigenvaluesRaw(Complex[] a, int n)
    {
        var vectors = new Complex[(long)n * n];
        var values = new Complex[n];
        var d = new Complex[(long)n * n];

        fixed (Complex* pA = a)
        fixed (Complex* pVectors = vectors)
        fixed (Complex* pValues = values)
        fixed (Complex* pD = d)
        {
            int result = z_eigen(false, n, pA, pVectors, pValues, pD);
            if (result != 0)
                throw new InvalidOperationException($"MKL z_eigen failed with code {result}");
        }

        return values;
    }

    /// <summary>
    /// Eigenvalues AND right eigenvectors from column-major Complex[] array.
    /// vectors[j * n + i] = i-th component of the j-th eigenvector.
    /// Uses MathNet z_eigen wrapper. Needs 3 × n×n arrays.
    /// Good for N ≤ 7.
    /// </summary>
    public static unsafe (Complex[] values, Complex[] vectors) EigenvaluesAndVectorsRaw(Complex[] a, int n)
    {
        var vectors = new Complex[(long)n * n];
        var values = new Complex[n];
        var d = new Complex[(long)n * n];

        fixed (Complex* pA = a)
        fixed (Complex* pVectors = vectors)
        fixed (Complex* pValues = values)
        fixed (Complex* pD = d)
        {
            int result = z_eigen(false, n, pA, pVectors, pValues, pD);
            if (result != 0)
                throw new InvalidOperationException($"MKL z_eigen failed with code {result}");
        }

        return (values, vectors);
    }

    /// <summary>
    /// Eigenvalues ONLY from column-major Complex[] managed array (LP64).
    /// For N ≤ 7 where n² fits in int.MaxValue.
    /// WARNING: input array 'a' is destroyed by LAPACK.
    /// </summary>
    public static unsafe Complex[] EigenvaluesOnlyRaw(Complex[] a, int n, Action<string>? log = null)
    {
        var w = new Complex[n];
        var rwork = new double[2 * n];
        var workQuery = new Complex[1];
        int lwork = -1;
        int info = 0;
        int ldvl = 1, ldvr = 1;
        byte jobN = (byte)'N';
        var vl = new Complex[1];
        var vr = new Complex[1];

        log?.Invoke("LAPACK zgeev workspace query...");

        fixed (Complex* pA = a)
        fixed (Complex* pW = w)
        fixed (Complex* pVL = vl)
        fixed (Complex* pVR = vr)
        fixed (Complex* pWork = workQuery)
        fixed (double* pRwork = rwork)
        {
            CallZgeev(&jobN, &jobN, &n, pA, &n, pW, pVL, &ldvl, pVR, &ldvr,
                       pWork, &lwork, pRwork, &info, log);
        }

        if (info != 0)
            throw new InvalidOperationException($"zgeev workspace query failed: info={info}");

        int optimalWork = (int)workQuery[0].Real;
        log?.Invoke($"Optimal workspace: {optimalWork} complex values ({optimalWork * 16.0 / 1e6:F1} MB)");
        var work = new Complex[optimalWork];
        lwork = optimalWork;

        log?.Invoke($"Running zgeev eigenvalue-only on {n}x{n} matrix...");

        fixed (Complex* pA = a)
        fixed (Complex* pW = w)
        fixed (Complex* pVL = vl)
        fixed (Complex* pVR = vr)
        fixed (Complex* pWork = work)
        fixed (double* pRwork = rwork)
        {
            CallZgeev(&jobN, &jobN, &n, pA, &n, pW, pVL, &ldvl, pVR, &ldvr,
                       pWork, &lwork, pRwork, &info, null);
        }

        if (info != 0)
            throw new InvalidOperationException($"zgeev failed: info={info}");

        log?.Invoke($"zgeev complete. {n} eigenvalues computed.");
        return w;
    }

    /// <summary>
    /// Eigenvalues AND right eigenvectors via direct LAPACK zgeev (LP64).
    /// Bypasses MathNet z_eigen wrapper which has internal allocation issues at large n.
    /// WARNING: input array 'a' is destroyed by LAPACK.
    /// </summary>
    public static unsafe (Complex[] values, Complex[] vectors) EigenvaluesAndVectorsDirectRaw(
        Complex[] a, int n, Action<string>? log = null)
    {
        var w = new Complex[n];
        var rwork = new double[2 * n];
        var workQuery = new Complex[1];
        int lwork = -1;
        int info = 0;
        int ldvl = 1;
        int ldvr = n;
        byte jobN = (byte)'N';
        byte jobV = (byte)'V';
        var vl = new Complex[1];
        var vr = new Complex[(long)n * n];

        log?.Invoke("LAPACK zgeev (with eigenvectors) workspace query...");

        fixed (Complex* pA = a)
        fixed (Complex* pW = w)
        fixed (Complex* pVL = vl)
        fixed (Complex* pVR = vr)
        fixed (Complex* pWork = workQuery)
        fixed (double* pRwork = rwork)
        {
            CallZgeev(&jobN, &jobV, &n, pA, &n, pW, pVL, &ldvl, pVR, &ldvr,
                       pWork, &lwork, pRwork, &info, log);
        }

        if (info != 0)
            throw new InvalidOperationException($"zgeev workspace query failed: info={info}");

        int optimalWork = (int)workQuery[0].Real;
        log?.Invoke($"Optimal workspace: {optimalWork} complex values ({optimalWork * 16.0 / 1e6:F1} MB)");
        var work = new Complex[optimalWork];
        lwork = optimalWork;

        log?.Invoke($"Running zgeev with eigenvectors on {n}x{n} matrix...");

        fixed (Complex* pA = a)
        fixed (Complex* pW = w)
        fixed (Complex* pVL = vl)
        fixed (Complex* pVR = vr)
        fixed (Complex* pWork = work)
        fixed (double* pRwork = rwork)
        {
            CallZgeev(&jobN, &jobV, &n, pA, &n, pW, pVL, &ldvl, pVR, &ldvr,
                       pWork, &lwork, pRwork, &info, null);
        }

        if (info != 0)
            throw new InvalidOperationException($"zgeev failed: info={info}");

        log?.Invoke($"zgeev complete. {n} eigenvalues + eigenvectors computed.");
        return (w, vr);
    }

    /// <summary>
    /// Eigenvalues AND both left+right eigenvectors via direct LAPACK zgeev (LP64).
    /// JOBVL='V', JOBVR='V'. Returns (values, leftVectors, rightVectors).
    /// Left eigenvectors u satisfy u^H * A = λ * u^H (stored column-major as rows of VL^H).
    /// Right eigenvectors v satisfy A * v = λ * v (stored column-major).
    /// WARNING: input array 'a' is destroyed by LAPACK. Needs ~4 × n² memory for n=16384.
    /// </summary>
    public static unsafe (Complex[] values, Complex[] leftVectors, Complex[] rightVectors)
        EigenvaluesLeftRightDirectRaw(Complex[] a, int n, Action<string>? log = null)
    {
        var w = new Complex[n];
        var rwork = new double[2 * n];
        var workQuery = new Complex[1];
        int lwork = -1;
        int info = 0;
        int ldvl = n;
        int ldvr = n;
        byte jobV = (byte)'V';
        var vl = new Complex[(long)n * n];
        var vr = new Complex[(long)n * n];

        log?.Invoke("LAPACK zgeev (left+right eigenvectors) workspace query...");

        fixed (Complex* pA = a)
        fixed (Complex* pW = w)
        fixed (Complex* pVL = vl)
        fixed (Complex* pVR = vr)
        fixed (Complex* pWork = workQuery)
        fixed (double* pRwork = rwork)
        {
            CallZgeev(&jobV, &jobV, &n, pA, &n, pW, pVL, &ldvl, pVR, &ldvr,
                       pWork, &lwork, pRwork, &info, log);
        }

        if (info != 0)
            throw new InvalidOperationException($"zgeev workspace query failed: info={info}");

        int optimalWork = (int)workQuery[0].Real;
        log?.Invoke($"Optimal workspace: {optimalWork} complex values ({optimalWork * 16.0 / 1e6:F1} MB)");
        var work = new Complex[optimalWork];
        lwork = optimalWork;

        log?.Invoke($"Running zgeev with left+right eigenvectors on {n}x{n} matrix...");

        fixed (Complex* pA = a)
        fixed (Complex* pW = w)
        fixed (Complex* pVL = vl)
        fixed (Complex* pVR = vr)
        fixed (Complex* pWork = work)
        fixed (double* pRwork = rwork)
        {
            CallZgeev(&jobV, &jobV, &n, pA, &n, pW, pVL, &ldvl, pVR, &ldvr,
                       pWork, &lwork, pRwork, &info, null);
        }

        if (info != 0)
            throw new InvalidOperationException($"zgeev failed: info={info}");

        log?.Invoke($"zgeev complete. {n} eigenvalues + left + right eigenvectors computed.");
        return (w, vl, vr);
    }

    /// <summary>
    /// LU-factorize a column-major n x n Complex[] in place via LAPACK zgetrf (LP64,
    /// OpenBLAS). On return, 'a' holds the packed L and U factors and 'ipiv' (length >= n)
    /// holds the 1-based pivot indices; both are inputs to <see cref="LuSolveRaw"/>.
    /// WARNING: 'a' is overwritten with the factorization; the original matrix is destroyed.
    ///
    /// <para>From 5000 rows on it runs on all cores, through a lease (an earlier lease keeps its own count): 9000 rows
    /// took 9.4 s on four threads, 5.5 on eight and 3.3 on 24, 13000 rows 15.3 s on eight and 9.2 on 24.</para>
    /// </summary>
    public static unsafe void LuFactorizeRaw(Complex[] a, int n, int[] ipiv, Action<string>? log = null)
    {
        EnsureThreadsConfigured();
        if (ipiv.Length < n)
            throw new ArgumentException($"ipiv must have length >= {n}; got {ipiv.Length}.", nameof(ipiv));
        using var allCores = n >= 5000 ? BlockSpectrum.BlockSolveParallelism.LeaseSolveThreads(1) : null;

        int m = n;
        int info = 0;
        log?.Invoke($"LAPACK zgetrf LU factorization on {n}x{n} matrix...");

        fixed (Complex* pA = a)
        fixed (int* pIpiv = ipiv)
        {
            zgetrf_openblas(&m, &n, pA, &n, pIpiv, &info);
        }

        if (info != 0)
            throw new InvalidOperationException(
                $"zgetrf failed: info={info} " +
                (info < 0 ? "(illegal argument)" : "(U is exactly singular)") + ".");

        log?.Invoke("zgetrf complete.");
    }

    /// <summary>
    /// Solve op(A) x = b in place using LU factors from <see cref="LuFactorizeRaw"/>, via
    /// LAPACK zgetrs (LP64, OpenBLAS). op(A) = A when <paramref name="conjugateTranspose"/>
    /// is false (TRANS='N'), or A^H when true (TRANS='C'). 'b' (length >= n) is overwritten
    /// with the solution x. 'a' and 'ipiv' must be the factors and pivots from a prior
    /// <see cref="LuFactorizeRaw"/> call on the same matrix.
    /// </summary>
    public static unsafe void LuSolveRaw(
        Complex[] a, int n, int[] ipiv, Complex[] b, bool conjugateTranspose, Action<string>? log = null)
    {
        if (b.Length < n)
            throw new ArgumentException($"b must have length >= {n}; got {b.Length}.", nameof(b));

        byte trans = conjugateTranspose ? (byte)'C' : (byte)'N';
        int nrhs = 1;
        int info = 0;

        fixed (Complex* pA = a)
        fixed (int* pIpiv = ipiv)
        fixed (Complex* pB = b)
        {
            zgetrs_openblas(&trans, &n, &nrhs, pA, &n, pIpiv, pB, &n, &info);
        }

        if (info != 0)
            throw new InvalidOperationException($"zgetrs failed: info={info} (illegal argument).");

        log?.Invoke($"zgetrs solve complete (trans={(char)trans}).");
    }

    /// <summary>The inverse of a column-major n × n matrix, from the LU factors with partial pivoting (zgesv on the
    /// identity; LP64, OpenBLAS). 'a' is overwritten with the factors.</summary>
    public static unsafe Complex[] InverseRaw(Complex[] a, int n)
    {
        EnsureThreadsConfigured();
        if (a.LongLength != (long)n * n)
            throw new ArgumentException($"a must hold {n} × {n} entries; got {a.LongLength}.", nameof(a));
        var inverse = new Complex[a.Length];
        for (int i = 0; i < n; i++) inverse[i * n + i] = Complex.One;
        var ipiv = new int[n];
        int info = 0;
        fixed (Complex* pA = a, pB = inverse)
        fixed (int* pIpiv = ipiv)
            zgesv_openblas(&n, &n, pA, &n, pIpiv, pB, &n, &info);
        if (info != 0)
            throw new InvalidOperationException(
                $"zgesv failed: info={info} " + (info < 0 ? "(illegal argument)" : "(the matrix is exactly singular)") + ".");
        return inverse;
    }

    /// <summary>LU-factorizes an n × n band matrix in place via LAPACK zgbtrf (LP64, OpenBLAS), with partial pivoting.
    /// 'band' is column-major with 2·lower + upper + 1 places per column (<see cref="ComplexBandMatrix"/> has the layout)
    /// and is overwritten by the factors; 'ipiv' (length ≥ n) receives the 1-based pivot rows. Both go into
    /// <see cref="BandLuSolveRaw"/>.</summary>
    public static unsafe void BandLuFactorizeRaw(Complex[] band, int n, int lower, int upper, int[] ipiv)
    {
        EnsureThreadsConfigured();
        if (ipiv.Length < n)
            throw new ArgumentException($"ipiv must have length >= {n}; got {ipiv.Length}.", nameof(ipiv));

        int m = n, leading = 2 * lower + upper + 1, info = 0;
        fixed (Complex* pBand = band)
        fixed (int* pIpiv = ipiv)
            zgbtrf_openblas(&m, &n, &lower, &upper, pBand, &leading, pIpiv, &info);

        if (info != 0)
            throw new InvalidOperationException(
                $"zgbtrf failed: info={info} " + (info < 0 ? "(illegal argument)" : "(U is exactly singular)") + ".");
    }

    /// <summary>Solves A·x = b, or A†·x = b, in place with the factors from <see cref="BandLuFactorizeRaw"/>, via LAPACK
    /// zgbtrs (LP64, OpenBLAS). 'b' (length ≥ n) is overwritten with x.</summary>
    public static unsafe void BandLuSolveRaw(
        Complex[] band, int n, int lower, int upper, int[] ipiv, Complex[] b, bool conjugateTranspose)
    {
        if (b.Length < n)
            throw new ArgumentException($"b must have length >= {n}; got {b.Length}.", nameof(b));

        byte trans = conjugateTranspose ? (byte)'C' : (byte)'N';
        int one = 1, leading = 2 * lower + upper + 1, info = 0;
        fixed (Complex* pBand = band)
        fixed (int* pIpiv = ipiv)
        fixed (Complex* pB = b)
            zgbtrs_openblas(&trans, &n, &lower, &upper, &one, pBand, &leading, pIpiv, pB, &n, &info);

        if (info != 0)
            throw new InvalidOperationException($"zgbtrs failed: info={info} (illegal argument).");
    }

    /// <summary>
    /// Solve R^T y = e_k directly via LAPACK zgesv (LP64).
    /// R is column-major in vectors[]. We build R^T column-major by transposing indices.
    /// WARNING: the transposed copy is destroyed by LAPACK.
    /// </summary>
    public static unsafe Complex[] SolveRTranspose(
        Complex[] vectors, int d2, int targetIndex, Action<string>? log = null)
    {
        int n = d2; // local copy for fixed block (can't take address of parameter used in lambda)

        // Build R^T in column-major: RT[col*n + row] = R^T[row,col] = R[col,row] = vectors[row*n + col]
        log?.Invoke($"Building R^T ({n}x{n}, {(long)n * n * 16 / 1e9:F1} GB)...");
        var rt = new Complex[(long)n * n];
        int nc = n; // capture for lambda
        Parallel.For(0, n, col =>
        {
            long colOff = (long)col * nc;
            for (int row = 0; row < nc; row++)
                rt[colOff + row] = vectors[(long)row * nc + col];
        });

        // RHS: e_k
        var b = new Complex[n];
        b[targetIndex] = Complex.One;

        var ipiv = new int[n];
        int nrhs = 1;
        int info = 0;

        log?.Invoke($"LAPACK zgesv ({n}x{n})...");
        fixed (Complex* pA = rt)
        fixed (Complex* pB = b)
        fixed (int* pIpiv = ipiv)
        {
            zgesv_openblas(&n, &nrhs, pA, &n, pIpiv, pB, &n, &info);
        }

        if (info != 0)
            throw new InvalidOperationException($"zgesv failed: info={info}");

        log?.Invoke("zgesv complete.");
        return b;
    }

    /// <summary>
    /// Eigenvalues ONLY from native pointer (unmanaged memory).
    /// Automatically selects LP64 or ILP64 based on matrix dimension.
    /// ILP64 required when n > 46340 (n² overflows int32).
    /// </summary>
    public static unsafe Complex[] EigenvaluesOnlyNative(IntPtr matrixPtr, int n, Action<string>? log = null)
    {
        if (n > Ilp64Threshold)
            return EigenvaluesOnlyNativeIlp64(matrixPtr, n, log);

        // LP64 path (same as before)
        var w = new Complex[n];
        var rwork = new double[2 * n];
        var workQuery = new Complex[1];
        int lwork = -1;
        int info = 0;
        int ldvl = 1, ldvr = 1;
        byte jobN = (byte)'N';
        var vl = new Complex[1];
        var vr = new Complex[1];
        var pA = (Complex*)matrixPtr;

        log?.Invoke($"LAPACK zgeev LP64 workspace query (n={n})...");

        fixed (Complex* pW = w, pVL = vl, pVR = vr, pWork = workQuery)
        fixed (double* pRwork = rwork)
        {
            CallZgeev(&jobN, &jobN, &n, pA, &n, pW, pVL, &ldvl, pVR, &ldvr,
                       pWork, &lwork, pRwork, &info, log);
        }

        if (info != 0)
            throw new InvalidOperationException($"zgeev workspace query failed: info={info}");

        int optimalWork = (int)workQuery[0].Real;
        log?.Invoke($"Optimal workspace: {optimalWork} ({optimalWork * 16.0 / 1e6:F1} MB)");
        var work = new Complex[optimalWork];
        lwork = optimalWork;

        log?.Invoke($"Running zgeev eigenvalue-only on {n}x{n} matrix...");

        fixed (Complex* pW = w, pVL = vl, pVR = vr, pWork = work)
        fixed (double* pRwork = rwork)
        {
            CallZgeev(&jobN, &jobN, &n, pA, &n, pW, pVL, &ldvl, pVR, &ldvr,
                       pWork, &lwork, pRwork, &info, null);
        }

        if (info != 0)
            throw new InvalidOperationException($"zgeev failed: info={info}");

        log?.Invoke($"zgeev complete. {n} eigenvalues computed.");
        return w;
    }

    /// <summary>
    /// ILP64 path: all LAPACK integer parameters are 64-bit.
    /// Required when n > 46340 (n² > int.MaxValue).
    /// Uses libopenblas64.dll (OpenBLAS built with USE64BITINT).
    /// </summary>
    public static unsafe Complex[] EigenvaluesOnlyNativeIlp64(IntPtr matrixPtr, int n, Action<string>? log = null)
    {
        EnsureThreadsConfigured();
        log?.Invoke($"Using ILP64 (64-bit int) path: n={n}, n²={(long)n * n:N0} > int.MaxValue");

        var w = new Complex[n];
        var rwork = new double[2 * n];
        var workQuery = new Complex[1];
        long lwork = -1;
        long info = 0;
        long n64 = n;
        long ldvl = 1, ldvr = 1;
        byte jobN = (byte)'N';
        var vl = new Complex[1];
        var vr = new Complex[1];
        var pA = (Complex*)matrixPtr;

        log?.Invoke("LAPACK zgeev ILP64 workspace query...");

        fixed (Complex* pW = w, pVL = vl, pVR = vr, pWork = workQuery)
        fixed (double* pRwork = rwork)
        {
            zgeev_openblas64(&jobN, &jobN, &n64, pA, &n64, pW,
                             pVL, &ldvl, pVR, &ldvr,
                             pWork, &lwork, pRwork, &info);
        }

        if (info != 0)
            throw new InvalidOperationException($"zgeev ILP64 workspace query failed: info={info}");

        long optimalWork = (long)workQuery[0].Real;
        log?.Invoke($"Optimal workspace: {optimalWork} complex values ({optimalWork * 16.0 / 1e6:F1} MB)");
        var work = new Complex[optimalWork];
        lwork = optimalWork;

        log?.Invoke($"Running zgeev ILP64 eigenvalue-only on {n}x{n} matrix...");

        fixed (Complex* pW = w, pVL = vl, pVR = vr, pWork = work)
        fixed (double* pRwork = rwork)
        {
            zgeev_openblas64(&jobN, &jobN, &n64, pA, &n64, pW,
                             pVL, &ldvl, pVR, &ldvr,
                             pWork, &lwork, pRwork, &info);
        }

        if (info != 0)
            throw new InvalidOperationException($"zgeev ILP64 failed: info={info}");

        log?.Invoke($"zgeev ILP64 complete. {n} eigenvalues computed.");
        return w;
    }
}
