// DATA-RESOURCES-001 - Resource provider layer: offline switch
// Evidence: docs/Evidence/DATA-RESOURCES-001-Evidence.md (S11.4)
// TestSpec: tests/TestSpecs/DATA-RESOURCES-001.md
// Source: datacache 2.0.0 offline.py (Apache-2.0) - https://pypi.org/project/datacache/
//         accepted values 1/true/yes/on and 0/false/no/off/"" (case-insensitive); anything else raises; an explicit False wins.

namespace Seqeron.Genomics.Tests.Unit.Infrastructure;

[TestFixture]
public class OfflineSwitch_Resolve_Tests
{
    private static Func<string, string?> Env(string key, string? value) => k => k == key ? value : null;

    #region Resolve(bool?, Func<string, string?>)

    // M22 - truthy spellings in OPENVAX_OFFLINE / DATACACHE_OFFLINE / SEQERON_OFFLINE (datacache offline.py, S11.4).
    [Test]
    public void Resolve_TruthyValues_AreTrue([Values("OPENVAX_OFFLINE", "DATACACHE_OFFLINE", "SEQERON_OFFLINE")] string key,
        [Values("1", "true", "yes", "on", "TRUE", "Yes", "ON")] string value)
    {
        Assert.That(OfflineSwitch.Resolve(null, Env(key, value)), Is.True, $"{key}={value} (datacache offline.py: 1/true/yes/on, case-insensitive)");
    }

    // M22 - falsy spellings, including the empty string.
    [Test]
    public void Resolve_FalsyValues_AreFalse([Values("OPENVAX_OFFLINE", "DATACACHE_OFFLINE", "SEQERON_OFFLINE")] string key,
        [Values("0", "false", "no", "off", "", "FALSE", "No", "OFF")] string value)
    {
        Assert.That(OfflineSwitch.Resolve(null, Env(key, value)), Is.False, $"{key}='{value}' (datacache offline.py: 0/false/no/off/\"\")");
    }

    // M22 - no variable and no explicit value: online.
    [Test]
    public void Resolve_NothingSet_IsFalse()
    {
        Assert.That(OfflineSwitch.Resolve(null, _ => null), Is.False, "unset environment = online (S11.4)");
    }

    // M22 - an unrecognised value raises instead of guessing.
    [Test]
    public void Resolve_InvalidValue_ThrowsArgumentException([Values("OPENVAX_OFFLINE", "DATACACHE_OFFLINE", "SEQERON_OFFLINE")] string key)
    {
        Assert.That(() => OfflineSwitch.Resolve(null, Env(key, "maybe")), NUnit.Framework.Throws.InstanceOf<ArgumentException>(), "datacache offline.py: anything else raises (S11.4)");
    }

    // M22 - an explicit false wins over the environment; an explicit true needs no environment.
    [Test]
    public void Resolve_ExplicitValueWinsOverEnvironment()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OfflineSwitch.Resolve(false, Env("OPENVAX_OFFLINE", "1")), Is.False, "explicit false overrides the variable (S11.4)");
            Assert.That(OfflineSwitch.Resolve(true, _ => null), Is.True, "explicit true with an empty environment (S11.4)");
        });
    }

    #endregion
}
