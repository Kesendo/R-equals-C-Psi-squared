using MathNet.Numerics.LinearAlgebra;
using RCPsiSquared.Core.ChainSystems;
using RCPsiSquared.Core.Lindblad;
using RCPsiSquared.Core.Receivers;
using RCPsiSquared.Core.States;
using Complex = System.Numerics.Complex;

namespace RCPsiSquared.Core.Tests.Receivers;

public class ReceiverTests
{
    [Fact]
    public void Constructor_RejectsUnnormalizedState()
    {
        int N = 3;
        var psi = MathNet.Numerics.LinearAlgebra.Vector<System.Numerics.Complex>.Build.Dense(1 << N);
        psi[0] = 2.0;
        Assert.Throws<ArgumentException>(() => new Receiver(psi));
    }

    [Fact]
    public void FromUnnormalized_NormalizesAndAccepts()
    {
        var psi = MathNet.Numerics.LinearAlgebra.Vector<System.Numerics.Complex>.Build.Dense(8);
        psi[0] = 3.0;
        psi[7] = 4.0;
        var r = Receiver.FromUnnormalized(psi);
        Assert.Equal(3, r.N);
        Assert.Equal(1.0, r.Psi.ConjugateDotProduct(r.Psi).Real, 10);
    }

    [Fact]
    public void BondingModeOne_IsF71PlusEigenstate()
    {
        // F65 mode k=1 at N=5: ψ_1(j) = sin(πj/6) for j=1..5 → symmetric pattern → F71 +1.
        var chain = new ChainSystem(N: 5, J: 1.0, GammaZero: 0.05);
        var r = Receiver.BondingMode(chain, k: 1);
        Assert.Equal(new ReceiverSignature(N: 5, F71Eigenvalue: +1, NSym: 2, NAsym: 2, BondBlockBalanced: true),
            r.Signature());
    }

    [Fact]
    public void Signature_AtN5_SplitsTheBondsEvenly()
    {
        var chain = new ChainSystem(N: 5, J: 1.0, GammaZero: 0.05);
        var r = Receiver.BondingMode(chain, k: 2);
        Assert.Equal(new ReceiverSignature(N: 5, F71Eigenvalue: -1, NSym: 2, NAsym: 2, BondBlockBalanced: true),
            r.Signature());
    }

    [Fact]
    public void Signature_AtN6_SplitsTheBondsUnevenly()
    {
        // Five bonds are two mirror pairs and the middle one: three even combinations, two odd.
        var chain = new ChainSystem(N: 6, J: 1.0, GammaZero: 0.05);
        var r = Receiver.BondingMode(chain, k: 2);
        Assert.Equal(new ReceiverSignature(N: 6, F71Eigenvalue: -1, NSym: 3, NAsym: 2, BondBlockBalanced: false),
            r.Signature());
    }

    [Theory]
    [InlineData(0b0101, 0.0)]
    [InlineData(0b0110, 0.1)]
    public void Signature_OfAStartThatIsNotItsOwnMirrorImage(int index, double partOf0001)
    {
        // No eigenvalue, and the block sizes of N = 4.
        var psi = Vector<Complex>.Build.Dense(1 << 4);
        psi[index] = 1.0;
        psi[0b0001] = partOf0001;
        Assert.Equal(new ReceiverSignature(N: 4, F71Eigenvalue: null, NSym: 2, NAsym: 1, BondBlockBalanced: false),
            Receiver.FromUnnormalized(psi).Signature());
    }

    /// <summary>|0…0⟩ and |bits⟩ have the same signature, yet only the second answers to the bonds. A bond, XY or
    /// Heisenberg, moves such a start exactly where its two qubits differ, and the light does not move it. So
    /// |0…0⟩ stays as it is however strong the bonds are, and how strongly a start answers cannot be read off the
    /// signature.</summary>
    [Theory]
    [InlineData("010", BondPerturbation.Kind.Heisenberg)]
    [InlineData("010", BondPerturbation.Kind.XY)]
    [InlineData("0110", BondPerturbation.Kind.Heisenberg)]
    [InlineData("0110", BondPerturbation.Kind.XY)]
    public void OneSignature_TwoAnswersToTheBonds(string bits, BondPerturbation.Kind kind)
    {
        int N = bits.Length, d = 1 << N;
        var light = PauliDephasingDissipator.BuildZ(Matrix<Complex>.Build.Dense(d, d), Enumerable.Repeat(0.05, N).ToArray());
        var bonds = Enumerable.Range(0, N - 1).Select(b => BondPerturbation.Build(N, b, b + 1, kind)).ToArray();
        Assert.True(light.FrobeniusNorm() > 0.0);

        var signatures = new List<ReceiverSignature>();
        foreach (string word in new[] { new string('0', N), bits })
        {
            int index = Convert.ToInt32(word, 2);
            var start = new Receiver(Vector<Complex>.Build.Dense(d, i => i == index ? 1.0 : 0.0));
            var rho = Vector<Complex>.Build.Dense(d * d, i => start.Rho[i / d, i % d]);
            Assert.Equal(0.0, (light * rho).L2Norm());
            Assert.Equal(word.Zip(word.Skip(1), (a, b) => a != b), bonds.Select(bond => (bond * rho).L2Norm() > 0.0));
            signatures.Add(start.Signature());
        }
        Assert.Equal(signatures[0], signatures[1]);
    }
}
