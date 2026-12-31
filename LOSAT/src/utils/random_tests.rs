//! The generators of pseudorandom numbers that the unit tests make their inputs with. Equal seeds
//! give equal numbers on every platform, so a test sees the same cases in every run.
//!
//! No NCBI counterpart: test plumbing (NCBI's own generator is `utils::random_gen`).

/// One generator: its state and its step. The constructors name the step and take the seed.
#[derive(Clone)]
pub(crate) struct Random {
    state: u64,
    step: fn(&mut u64) -> u64,
}

impl Random {
    /// Marsaglia's xorshift with the shifts 13, 7 and 17. The seed is not 0 (0 gives only 0).
    pub(crate) fn xorshift(seed: u64) -> Self {
        Self {
            state: seed,
            step: |state| {
                *state ^= *state << 13;
                *state ^= *state >> 7;
                *state ^= *state << 17;
                *state
            },
        }
    }

    /// Vigna's xorshift64*: the shifts 12, 25 and 27, and a multiplied output. The seed is not 0.
    pub(crate) fn xorshift_star(seed: u64) -> Self {
        Self {
            state: seed,
            step: |state| {
                *state ^= *state >> 12;
                *state ^= *state << 25;
                *state ^= *state >> 27;
                state.wrapping_mul(0x2545_f491_4f6c_dd1d)
            },
        }
    }

    /// Knuth's linear congruential generator, of which each number is the upper 31 bits.
    pub(crate) fn lcg(seed: u64) -> Self {
        Self {
            state: seed,
            step: |state| {
                *state = state
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1_442_695_040_888_963_407);
                *state >> 33
            },
        }
    }

    /// Steele, Lea and Flood's SplitMix64. Every seed is good.
    pub(crate) fn splitmix(seed: u64) -> Self {
        Self {
            state: seed,
            step: |state| {
                *state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
                let mut mixed = *state;
                mixed = (mixed ^ (mixed >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
                mixed = (mixed ^ (mixed >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
                mixed ^ (mixed >> 31)
            },
        }
    }

    /// The next number.
    pub(crate) fn next(&mut self) -> u64 {
        (self.step)(&mut self.state)
    }

    /// The next number modulo `n`, in the type of `n`; 0 when `n` is 0.
    pub(crate) fn below<N: Bound>(&mut self, n: N) -> N {
        N::from_u64(self.next() % n.to_u64().max(1))
    }

    /// `low` plus the next number modulo the count of the integers from `low` to `high`, both
    /// included.
    pub(crate) fn between(&mut self, low: i32, high: i32) -> i32 {
        low + self.below(high - low + 1)
    }

    /// The upper 53 bits of the next number as a fraction of 1.
    pub(crate) fn unit(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }

    /// The value at the place [`Random::below`] gives for their count.
    pub(crate) fn pick<T: Copy>(&mut self, values: &[T]) -> T {
        values[self.below(values.len())]
    }

    /// `length` values, each [`Random::pick`]ed.
    pub(crate) fn picks<T: Copy>(&mut self, values: &[T], length: usize) -> Vec<T> {
        (0..length).map(|_| self.pick(values)).collect()
    }
}

/// The integer types of [`Random::below`]. A bound is not negative.
pub(crate) trait Bound: Copy {
    fn to_u64(self) -> u64;
    fn from_u64(value: u64) -> Self;
}

macro_rules! bounds {
    ($($integer:ty)*) => {$(
        impl Bound for $integer {
            fn to_u64(self) -> u64 {
                u64::try_from(self).expect("a bound is not negative")
            }
            fn from_u64(value: u64) -> Self {
                value.try_into().expect("the value is below a bound of its type")
            }
        }
    )*};
}
bounds!(u8 u32 u64 usize i32 i64);

/// The first numbers of each step, computed outside this file (Python, from the published
/// definitions): a changed step would change the cases of every test that uses it.
#[test]
fn each_step_gives_its_known_numbers() {
    let known: [(Random, [u64; 3]); 4] = [
        (
            Random::xorshift(1),
            [0x4082_2041, 0x1000_4106_0c01_1441, 0x9e8b_2325_c8f3_382d],
        ),
        (
            Random::xorshift_star(1),
            [
                0x47e4_ce4b_896c_dd1d,
                0xabcf_a6a8_e079_651d,
                0x0304_e771_4a5f_abc4,
            ],
        ),
        (Random::lcg(1), [0x362b_b7d6, 0x4134_4359, 0x7a8b_ffb3]),
        (
            Random::splitmix(1),
            [
                0x910a_2dec_8902_5cc1,
                0xbeeb_8da1_658e_ec67,
                0xe718_94b1_b503_4fb7,
            ],
        ),
    ];
    for (mut random, [first, second, thousandth]) in known {
        let numbers: Vec<u64> = (0..1000).map(|_| random.next()).collect();
        assert_eq!(
            [numbers[0], numbers[1], numbers[999]],
            [first, second, thousandth]
        );
    }
}

#[test]
fn a_number_below_a_bound_is_the_remainder() {
    let (mut random, mut same) = (Random::xorshift(7), Random::xorshift(7));
    assert_eq!(random.below(10_u8), (same.next() % 10) as u8);
    assert_eq!(random.below(u64::MAX), same.next() % u64::MAX);
    assert_eq!(random.below(0_usize), 0);
    same.next();
    assert_eq!(random.between(-3, 3), -3 + (same.next() % 7) as i32);
    assert_eq!(random.pick(b"ACGT"), b"ACGT"[(same.next() % 4) as usize]);
    assert_eq!(random.unit(), same.unit());
}
