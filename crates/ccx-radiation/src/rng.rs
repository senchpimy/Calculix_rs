//! Deterministic pseudo random numbers used by the Monte Carlo view factor
//! estimator.
//!
//! The generator is xoshiro256++ (Blackman & Vigna, 2018) seeded through
//! SplitMix64.  It is implemented here instead of pulling in a crate: the
//! project deliberately keeps its dependency list minimal, and the generator
//! must be bit-reproducible on every platform so that a given
//! [`ViewFactorOptions::seed`](crate::ViewFactorOptions) always yields the same
//! view factors.

/// Golden ratio constant used to derive independent streams.
const GOLDEN_GAMMA: u64 = 0x9e37_79b9_7f4a_7c15;
/// SplitMix64 finaliser.
fn splitmix64(state: &mut u64) -> u64 {
    *state = state.wrapping_add(GOLDEN_GAMMA);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

fn rotl(x: u64, k: u32) -> u64 {
    x.rotate_left(k)
}

/// xoshiro256++ generator with an explicit seed.
#[derive(Debug, Clone)]
pub(crate) struct Rng {
    state: [u64; 4],
}

impl Rng {
    /// Creates a generator from a global `seed` and a per-patch `stream`
    /// number.
    ///
    /// Each patch uses its own stream so that the factors of patch `i` do not
    /// depend on how many patches follow it (the estimator of row `i` is
    /// reproducible in isolation).
    pub(crate) fn from_seed(seed: u64, stream: u64) -> Self {
        let mut sm = seed ^ stream.wrapping_mul(GOLDEN_GAMMA);
        let mut state = [0u64; 4];
        for word in &mut state {
            *word = splitmix64(&mut sm);
        }
        if state == [0; 4] {
            // xoshiro must never run from the all-zero state.
            state = [0x9e37_79b9_7f4a_7c15, 1, 2, 3];
        }
        Self { state }
    }

    /// Next 64 random bits.
    pub(crate) fn next_u64(&mut self) -> u64 {
        let s = &mut self.state;
        let result = rotl(s[0].wrapping_add(s[3]), 23).wrapping_add(s[0]);
        let t = s[1] << 17;
        s[2] ^= s[0];
        s[3] ^= s[1];
        s[1] ^= s[2];
        s[0] ^= s[3];
        s[2] ^= t;
        s[3] = rotl(s[3], 45);
        result
    }

    /// Uniform number in `[0, 1)` with 53 random bits.
    pub(crate) fn next_f64(&mut self) -> f64 {
        // 2^-53
        (self.next_u64() >> 11) as f64 * (1.0 / 9_007_199_254_740_992.0)
    }
}

#[cfg(test)]
mod tests {
    use super::Rng;

    #[test]
    fn same_seed_same_stream() {
        let mut a = Rng::from_seed(42, 7);
        let mut b = Rng::from_seed(42, 7);
        for _ in 0..1000 {
            assert_eq!(a.next_u64(), b.next_u64());
        }
    }

    #[test]
    fn different_streams_differ() {
        let mut a = Rng::from_seed(42, 1);
        let mut b = Rng::from_seed(42, 2);
        assert_ne!(a.next_u64(), b.next_u64());
    }

    #[test]
    fn floats_are_in_unit_interval() {
        let mut rng = Rng::from_seed(0, 0);
        for _ in 0..10_000 {
            let x = rng.next_f64();
            assert!((0.0..1.0).contains(&x));
        }
    }
}
