//! Binary generalized Goppa construction and bounded-distance decoding.
use crate::algebra::{add, derivative, trim, Euclid, Field, Poly};
use std::{collections::HashSet, error::Error, fmt};

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum LgError {
    InvalidInput(String),
    NoErrorInDecodingRadius,
}

impl fmt::Display for LgError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidInput(message) => f.write_str(message),
            Self::NoErrorInDecodingRadius => {
                f.write_str("no error found within the decoding radius")
            }
        }
    }
}

impl Error for LgError {}

fn invalid(message: impl Into<String>) -> LgError {
    LgError::InvalidInput(message.into())
}

/// A binary code with distinct monic irreducible locators and square-free G.
/// Field elements are bit-packed, and polynomial coefficients are low degree first.
pub struct LgCode {
    field: Field,
    locators: Vec<Poly>,
    goppa: Poly,
    squared_goppa: Poly,
    columns: Vec<Poly>,
    doubled_columns: Vec<Poly>,
    echelon: Vec<Vec<u8>>,
    pivots: Vec<usize>,
    free: Vec<usize>,
    radius: usize,
}

impl LgCode {
    pub fn new(
        field_modulus: u32,
        mut goppa: Vec<u16>,
        mut locators: Vec<Vec<u16>>,
    ) -> Result<Self, LgError> {
        let field = Field::new(field_modulus).ok_or_else(|| {
            invalid("field modulus must be binary irreducible of degree 1 through 16")
        })?;
        validate_poly(field, &mut goppa)?;
        if goppa.len() < 2 || field.gcd(goppa.clone(), derivative(&goppa)) != [1] {
            return Err(invalid("G must be nonconstant and square-free"));
        }
        let goppa = field.monic(&goppa);
        let squared_goppa = field.product(&goppa, &goppa);
        if locators.is_empty() {
            return Err(invalid("provide at least one locator"));
        }
        let mut seen = HashSet::new();
        let mut doubled_columns = Vec::new();
        for locator in &mut locators {
            validate_poly(field, locator)?;
            if locator.last() != Some(&1) || !field.is_irreducible(locator) {
                return Err(invalid("locators must be monic irreducible polynomials"));
            }
            if !seen.insert(locator.clone()) {
                return Err(invalid("locators must be distinct"));
            }
            let reduced = field.rem(locator, &squared_goppa);
            let (gcd, multiplier) = Euclid::new(&squared_goppa, reduced).below(field, 1);
            if gcd.is_empty() {
                return Err(invalid("each locator must be coprime to G"));
            }
            let scaled_inverse = field.product(&multiplier, &derivative(locator));
            let column = field.div_rem(&scaled_inverse, &gcd).0;
            doubled_columns.push(field.rem(&column, &squared_goppa));
        }
        let columns: Vec<_> = doubled_columns
            .iter()
            .map(|c| field.rem(c, &goppa))
            .collect();
        let rows = binary_rows(&columns, field.degree as usize, goppa.len() - 1);
        let (echelon, pivots, free) = reduce_binary(rows, locators.len());
        let max_degree = locators.iter().map(|f| f.len() - 1).max().unwrap();
        let radius = (goppa.len() - 1) / max_degree;
        Ok(Self {
            field,
            locators,
            goppa,
            squared_goppa,
            columns,
            doubled_columns,
            echelon,
            pivots,
            free,
            radius,
        })
    }

    pub fn length(&self) -> usize {
        self.locators.len()
    }

    pub fn dimension(&self) -> usize {
        self.free.len()
    }

    pub fn decoding_radius(&self) -> usize {
        self.radius
    }

    /// Row order is coefficient degree first, then bit index within the field element.
    pub fn parity_check(&self) -> Vec<Vec<u8>> {
        binary_rows(
            &self.columns,
            self.field.degree as usize,
            self.goppa.len() - 1,
        )
    }

    /// One field coefficient per entry, padded to degree(G) entries.
    pub fn syndrome(&self, word: &[u8]) -> Result<Vec<u16>, LgError> {
        validate_bits(word, self.length())?;
        let mut syndrome = sum_columns(&self.columns, word);
        syndrome.resize(self.goppa.len() - 1, 0);
        Ok(syndrome)
    }

    /// Information bits are placed in the free columns in ascending index order.
    pub fn encode(&self, message: &[u8]) -> Result<Vec<u8>, LgError> {
        validate_bits(message, self.dimension())?;
        let mut word = vec![0; self.length()];
        for (&bit, &column) in message.iter().zip(&self.free) {
            word[column] = bit;
        }
        for (row, &pivot) in self.echelon.iter().zip(&self.pivots) {
            word[pivot] = self.free.iter().fold(0, |acc, &i| acc ^ (row[i] & word[i]));
        }
        Ok(word)
    }

    /// Returns the corrected word and the zero-based error positions.
    pub fn decode(&self, received: &[u8]) -> Result<(Vec<u8>, Vec<usize>), LgError> {
        validate_bits(received, self.length())?;
        let syndrome = sum_columns(&self.doubled_columns, received);
        if syndrome.is_empty() {
            return Ok((received.to_vec(), Vec::new()));
        }
        let field = self.field;
        let r = self.goppa.len() - 1;
        let (remainder, locator) =
            Euclid::new(&self.squared_goppa, syndrome.clone()).below(field, r);
        let failure = LgError::NoErrorInDecodingRadius;
        if locator.len() < 2 || locator.len() > r + 1 || remainder.is_empty() {
            return Err(failure);
        }
        let locator = field.monic(&locator);
        let mut product = vec![1];
        let mut indices = Vec::new();
        let mut error = vec![0; self.length()];
        for (i, f) in self.locators.iter().enumerate() {
            if field.rem(&locator, f).is_empty() {
                product = field.product(&product, f);
                indices.push(i);
                error[i] = 1;
            }
        }
        if product != locator
            || indices.len() > self.radius
            || sum_columns(&self.doubled_columns, &error) != syndrome
        {
            return Err(failure);
        }
        let corrected = received.iter().zip(error).map(|(&a, b)| a ^ b).collect();
        Ok((corrected, indices))
    }
}

fn validate_poly(field: Field, poly: &mut Poly) -> Result<(), LgError> {
    if !poly.iter().all(|&coefficient| field.contains(coefficient)) {
        return Err(invalid("polynomial coefficient is outside the field"));
    }
    trim(poly);
    Ok(())
}

fn validate_bits(bits: &[u8], length: usize) -> Result<(), LgError> {
    if bits.len() != length || bits.iter().any(|&bit| bit > 1) {
        return Err(invalid(format!("expected {length} binary entries")));
    }
    Ok(())
}

fn sum_columns(columns: &[Poly], word: &[u8]) -> Poly {
    columns
        .iter()
        .zip(word)
        .filter(|&(_, &bit)| bit == 1)
        .fold(Vec::new(), |sum, (column, _)| add(&sum, column))
}

fn binary_rows(columns: &[Poly], bits: usize, coefficients: usize) -> Vec<Vec<u8>> {
    (0..bits * coefficients)
        .map(|row| {
            columns
                .iter()
                .map(|column| {
                    let coefficient = column.get(row / bits).copied().unwrap_or(0);
                    ((coefficient >> (row % bits)) & 1) as u8
                })
                .collect()
        })
        .collect()
}

fn reduce_binary(mut rows: Vec<Vec<u8>>, n: usize) -> (Vec<Vec<u8>>, Vec<usize>, Vec<usize>) {
    let mut pivots = Vec::new();
    let mut free = Vec::new();
    for column in 0..n {
        let rank = pivots.len();
        let Some(pivot) = (rank..rows.len()).find(|&i| rows[i][column] == 1) else {
            free.push(column);
            continue;
        };
        rows.swap(rank, pivot);
        let row = rows[rank].clone();
        for (i, other) in rows.iter_mut().enumerate() {
            if i != rank && other[column] == 1 {
                for (value, &bit) in other.iter_mut().zip(&row) {
                    *value ^= bit;
                }
            }
        }
        pivots.push(column);
    }
    rows.truncate(pivots.len());
    (rows, pivots, free)
}
