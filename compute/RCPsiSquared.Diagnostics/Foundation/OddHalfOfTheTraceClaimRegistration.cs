using RCPsiSquared.Runtime.ObjectManager;

namespace RCPsiSquared.Diagnostics.Foundation;

/// <summary>Wiring of <see cref="OddHalfOfTheTraceClaim"/> (F174; Tier1Derived). No typed parent: the proof uses the Dyson
/// series and the trace of ρ ↦ XρY, no claim of the registry. The sign in F117 and in the sodium chain's p_{4d+3} is its
/// case at the first odd order, but both were derived on routes of their own, so no edge is set in either direction; the
/// claim names them in its node "cases at the first odd order".</summary>
public static class OddHalfOfTheTraceClaimRegistration
{
    public static ClaimRegistryBuilder RegisterOddHalfOfTheTraceClaim(this ClaimRegistryBuilder builder) =>
        builder.Register<OddHalfOfTheTraceClaim>(_ => new OddHalfOfTheTraceClaim());
}
