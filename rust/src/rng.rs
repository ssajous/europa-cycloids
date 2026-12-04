//! A small seedable random number generator (xoshiro256++ seeded through SplitMix64), used to draw batches and to
//! re-draw parameters that leave an `unstick` constraint. Not cryptographic.

#[derive(Clone, Debug)]
pub struct Rng {
    state: [u64; 4],
}

impl Rng {
    pub fn new(seed: u64) -> Self {
        let mut mixer = seed;
        let mut next = || {
            mixer = mixer.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut value = mixer;
            value = (value ^ (value >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            value = (value ^ (value >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            value ^ (value >> 31)
        };

        Rng { state: [next(), next(), next(), next()] }
    }

    pub fn next_u64(&mut self) -> u64 {
        let state = &mut self.state;
        let result = state[0].wrapping_add(state[3]).rotate_left(23).wrapping_add(state[0]);

        let shifted = state[1] << 17;
        state[2] ^= state[0];
        state[3] ^= state[1];
        state[1] ^= state[2];
        state[0] ^= state[3];
        state[2] ^= shifted;
        state[3] = state[3].rotate_left(45);

        result
    }

    /// A uniform value in [0, 1).
    pub fn uniform(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 * (1.0 / (1u64 << 53) as f64)
    }

    /// A uniform integer in [0, bound), without modulo bias. `bound` must be positive.
    pub fn below(&mut self, bound: usize) -> usize {
        let bound = bound as u64;
        // Reject the top sliver of the range that would make some remainders more likely than others
        let limit = u64::MAX - u64::MAX % bound;
        loop {
            let value = self.next_u64();
            if value < limit {
                return (value % bound) as usize;
            }
        }
    }

    /// Moves a uniform random sample of `count` distinct items to the front of `pool` (a partial Fisher-Yates
    /// shuffle). `count` must not exceed the length of `pool`.
    pub fn sample_to_front(&mut self, pool: &mut [usize], count: usize) {
        for position in 0..count {
            let other = position + self.below(pool.len() - position);
            pool.swap(position, other);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn same_seed_gives_same_sequence() {
        let (mut first, mut second, mut other) = (Rng::new(7), Rng::new(7), Rng::new(8));
        let values: Vec<u64> = (0..5).map(|_| first.next_u64()).collect();

        assert_eq!(values, (0..5).map(|_| second.next_u64()).collect::<Vec<_>>());
        assert_ne!(values, (0..5).map(|_| other.next_u64()).collect::<Vec<_>>());
    }

    #[test]
    fn zero_seed_does_not_give_a_stuck_generator() {
        let mut rng = Rng::new(0);
        let values: Vec<u64> = (0..4).map(|_| rng.next_u64()).collect();
        assert!(values.iter().all(|&value| value != 0));
        assert!(values.windows(2).all(|pair| pair[0] != pair[1]));
    }

    #[test]
    fn uniform_values_cover_the_unit_interval() {
        let mut rng = Rng::new(1);
        let values: Vec<f64> = (0..10_000).map(|_| rng.uniform()).collect();

        assert!(values.iter().all(|value| (0.0..1.0).contains(value)));
        let mean = values.iter().sum::<f64>() / values.len() as f64;
        assert!((mean - 0.5).abs() < 0.02, "mean was {mean}");
    }

    #[test]
    fn below_stays_under_the_bound_and_reaches_every_value() {
        let mut rng = Rng::new(2);
        let mut seen = [false; 5];
        for _ in 0..500 {
            seen[rng.below(5)] = true;
        }
        assert!(seen.iter().all(|&hit| hit));
        assert_eq!(rng.below(1), 0);
    }

    #[test]
    fn samples_are_distinct_and_every_item_gets_drawn() {
        let mut rng = Rng::new(3);
        let mut pool: Vec<usize> = (0..20).collect();
        let mut drawn = [0usize; 20];

        for _ in 0..2000 {
            rng.sample_to_front(&mut pool, 4);
            let mut sample = pool[..4].to_vec();
            sample.sort_unstable();
            sample.dedup();
            assert_eq!(sample.len(), 4);
            for item in sample {
                drawn[item] += 1;
            }
        }

        // Each item is expected 400 times
        assert!(drawn.iter().all(|&count| (300..500).contains(&count)), "{drawn:?}");

        let mut all = pool.clone();
        all.sort_unstable();
        assert_eq!(all, (0..20).collect::<Vec<_>>());
    }
}
