using System.Reflection;
using RCPsiSquared.Diagnostics.F87;
using RCPsiSquared.Diagnostics.Foundation;
using RCPsiSquared.Diagnostics.Knowledge;

namespace RCPsiSquared.Runtime.Tests.AnchorAudit;

/// <summary><see cref="KnowledgeRegistryFactory.BuildDefault"/> constructs every registered Claim, for each
/// <c>knowledge</c> and <c>inspect</c> command and each test that asks for the registry. What a claim recomputes
/// (a battery, a spectrum) therefore sits in a <see cref="Lazy{T}"/> and runs when it is read.
///
/// <para>The guard reads every such field of every registered claim right after a build: none may have run, and the
/// claims whose batteries cost the most must hold theirs that way. A new claim that computes in its constructor
/// without a Lazy is not seen here; it shows in the time of a build.</para></summary>
public class RegistryBuildComputesNothingTests
{
    [Fact]
    public void AfterABuild_NoLazyOfAnyClaimHasRun()
    {
        var lazies = KnowledgeRegistryFactory.BuildDefault().All().SelectMany(LaziesOf).ToList();

        Assert.Superset(
            new HashSet<string>(StringComparer.Ordinal)
            {
                nameof(PalindromeSoftCertifierClaim), nameof(HandoverFloorClaim),
                nameof(SurvivalIncompletenessMirrorClaim), nameof(GoldenRouterClaim),
            },
            lazies.Select(l => l.Claim).ToHashSet(StringComparer.Ordinal));

        var ran = lazies.Where(l => l.HasRun).Select(l => $"{l.Claim}.{l.Field}").ToList();
        Assert.True(ran.Count == 0, "the registry build itself ran:\n  - " + string.Join("\n  - ", ran));
    }

    private static IEnumerable<(string Claim, string Field, bool HasRun)> LaziesOf(object claim)
    {
        for (var t = claim.GetType(); t is not null; t = t.BaseType)
            foreach (var f in t.GetFields(BindingFlags.Instance | BindingFlags.NonPublic | BindingFlags.Public | BindingFlags.DeclaredOnly))
                if (f.FieldType.IsGenericType && f.FieldType.GetGenericTypeDefinition() == typeof(Lazy<>)
                    && f.GetValue(claim) is { } lazy)
                    yield return (claim.GetType().Name, f.Name,
                        (bool)f.FieldType.GetProperty(nameof(Lazy<int>.IsValueCreated))!.GetValue(lazy)!);
    }
}
