//! Variable-time polynomial arithmetic for the teaching decoder.
pub(crate) type Poly = Vec<u16>;

pub(crate) fn trim(poly: &mut Poly) {
    while poly.last() == Some(&0) {
        poly.pop();
    }
}

pub(crate) fn add(left: &[u16], right: &[u16]) -> Poly {
    let mut result = vec![0; left.len().max(right.len())];
    for (slot, coeff) in result.iter_mut().zip(left) {
        *slot ^= coeff;
    }
    for (slot, coeff) in result.iter_mut().zip(right) {
        *slot ^= coeff;
    }
    trim(&mut result);
    result
}

pub(crate) fn derivative(poly: &[u16]) -> Poly {
    let mut result: Poly = poly
        .iter()
        .copied()
        .enumerate()
        .skip(1)
        .map(|(degree, coeff)| if degree % 2 == 1 { coeff } else { 0 })
        .collect();
    trim(&mut result);
    result
}

#[derive(Clone, Copy)]
pub(crate) struct Field {
    pub(crate) degree: u32,
    modulus: u32,
}

impl Field {
    pub(crate) fn new(modulus: u32) -> Option<Self> {
        let degree = modulus.checked_ilog2()?;
        if !(1..=16).contains(&degree) {
            return None;
        }
        let binary = Self {
            degree: 1,
            modulus: 0b11,
        };
        let polynomial: Poly = (0..=degree).map(|i| ((modulus >> i) & 1) as u16).collect();
        binary
            .is_irreducible(&polynomial)
            .then_some(Self { degree, modulus })
    }

    pub(crate) fn contains(self, value: u16) -> bool {
        u32::from(value) < (1 << self.degree)
    }

    fn mul(self, a: u16, b: u16) -> u16 {
        let mut a = u32::from(a);
        let mut b = b;
        let mut result = 0;
        let carry = 1 << self.degree;
        while b != 0 {
            if b & 1 == 1 {
                result ^= a;
            }
            b >>= 1;
            a <<= 1;
            if a & carry != 0 {
                a ^= self.modulus;
            }
        }
        result as u16
    }

    fn inverse(self, mut value: u16) -> u16 {
        debug_assert_ne!(value, 0);
        let mut power = (1 << self.degree) - 2;
        let mut result = 1;
        while power > 0 {
            if power & 1 == 1 {
                result = self.mul(result, value);
            }
            value = self.mul(value, value);
            power >>= 1;
        }
        result
    }

    pub(crate) fn scale(self, poly: &[u16], factor: u16) -> Poly {
        let mut result: Poly = poly.iter().map(|&c| self.mul(c, factor)).collect();
        trim(&mut result);
        result
    }

    pub(crate) fn monic(self, poly: &[u16]) -> Poly {
        self.scale(
            poly,
            self.inverse(*poly.last().expect("nonzero polynomial")),
        )
    }

    pub(crate) fn product(self, left: &[u16], right: &[u16]) -> Poly {
        if left.is_empty() || right.is_empty() {
            return Vec::new();
        }
        let mut result = vec![0; left.len() + right.len() - 1];
        for (i, &a) in left.iter().enumerate() {
            for (j, &b) in right.iter().enumerate() {
                result[i + j] ^= self.mul(a, b);
            }
        }
        trim(&mut result);
        result
    }

    pub(crate) fn div_rem(self, numerator: &[u16], denominator: &[u16]) -> (Poly, Poly) {
        assert!(!denominator.is_empty());
        let mut remainder = numerator.to_vec();
        let mut quotient = vec![0; (remainder.len() + 1).saturating_sub(denominator.len())];
        let inv_leading = self.inverse(*denominator.last().unwrap());
        while remainder.len() >= denominator.len() {
            let shift = remainder.len() - denominator.len();
            let coeff = self.mul(*remainder.last().unwrap(), inv_leading);
            quotient[shift] = coeff;
            for (slot, &value) in remainder[shift..].iter_mut().zip(denominator) {
                *slot ^= self.mul(value, coeff);
            }
            trim(&mut remainder);
        }
        (quotient, remainder)
    }

    pub(crate) fn rem(self, numerator: &[u16], modulus: &[u16]) -> Poly {
        self.div_rem(numerator, modulus).1
    }

    pub(crate) fn gcd(self, mut left: Poly, mut right: Poly) -> Poly {
        while !right.is_empty() {
            let remainder = self.rem(&left, &right);
            left = right;
            right = remainder;
        }
        if left.is_empty() {
            left
        } else {
            self.monic(&left)
        }
    }

    pub(crate) fn is_irreducible(self, poly: &[u16]) -> bool {
        if poly.len() < 2 {
            return false;
        }
        let x = vec![0, 1];
        let mut frobenius = x.clone();
        for _ in 0..(poly.len() - 1) / 2 {
            for _ in 0..self.degree {
                frobenius = self.rem(&self.product(&frobenius, &frobenius), poly);
            }
            if self.gcd(poly.to_vec(), add(&frobenius, &x)) != [1] {
                return false;
            }
        }
        true
    }
}

/// Euclidean remainders paired with their multipliers of the second input.
pub(crate) struct Euclid {
    previous: (Poly, Poly),
    current: (Poly, Poly),
}

impl Euclid {
    pub(crate) fn new(modulus: &[u16], value: Poly) -> Self {
        Self {
            previous: (modulus.to_vec(), vec![]),
            current: (value, vec![1]),
        }
    }

    pub(crate) fn step(&mut self, field: Field) {
        let (quotient, remainder) = field.div_rem(&self.previous.0, &self.current.0);
        let coefficient = add(&self.previous.1, &field.product(&quotient, &self.current.1));
        self.previous = std::mem::replace(&mut self.current, (remainder, coefficient));
    }

    /// Stop once the current remainder has degree below the specified threshold.
    pub(crate) fn below(mut self, field: Field, threshold: usize) -> (Poly, Poly) {
        while self.current.0.len() > threshold {
            self.step(field);
        }
        self.current
    }
}
