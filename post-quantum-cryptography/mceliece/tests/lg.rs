use mceliece_lab::lg::{LgCode, LgError};

fn example() -> LgCode {
    LgCode::new(
        0b111,
        vec![2, 1, 1],
        vec![
            vec![0, 1],
            vec![1, 1],
            vec![2, 1],
            vec![3, 1],
            vec![3, 1, 1],
            vec![1, 2, 1],
        ],
    )
    .unwrap()
}

fn bits(value: usize, size: usize) -> Vec<u8> {
    (0..size).map(|i| ((value >> i) & 1) as u8).collect()
}

#[test]
fn mixed_locators_match_the_worked_example_and_exhaustive_oracle() {
    let code = example();
    assert_eq!(
        (code.length(), code.dimension(), code.decoding_radius()),
        (6, 2, 1)
    );
    let matrix = code.parity_check();
    let columns: Vec<_> = (0..6)
        .map(|column| {
            matrix
                .iter()
                .enumerate()
                .map(|(i, row)| usize::from(row[column]) << i)
                .sum::<usize>()
        })
        .collect();
    assert_eq!(columns, [15, 12, 9, 11, 1, 8]);

    let words: Vec<_> = (0..4).map(|m| code.encode(&bits(m, 2)).unwrap()).collect();
    for word in &words {
        assert_eq!(code.syndrome(word).unwrap(), [0, 0]);
    }
    for value in 0..64 {
        let received = bits(value, 6);
        let expected = words.iter().find_map(|word| {
            let errors: Vec<_> = (0..6).filter(|&i| word[i] != received[i]).collect();
            (errors.len() <= 1).then(|| (word.clone(), errors))
        });
        assert_eq!(
            code.decode(&received).ok(),
            expected,
            "received {received:?}"
        );
    }
}

#[test]
fn degree_two_goppa_decodes_two_linear_errors() {
    let code = LgCode::new(0b1011, vec![0, 1, 1], (2..8).map(|a| vec![a, 1]).collect()).unwrap();
    assert_eq!(code.decoding_radius(), 2);
    for i in 0..code.length() {
        for j in i + 1..code.length() {
            let mut word = vec![0; code.length()];
            word[i] = 1;
            word[j] = 1;
            assert_eq!(
                code.decode(&word).unwrap(),
                (vec![0; code.length()], vec![i, j])
            );
        }
    }
}

#[test]
fn degree_four_goppa_decodes_two_quadratic_errors() {
    let code = LgCode::new(
        0b111,
        vec![0, 2, 3, 0, 1],
        vec![vec![2, 1], vec![3, 1], vec![3, 1, 1], vec![1, 2, 1]],
    )
    .unwrap();
    assert_eq!(code.decoding_radius(), 2);
    assert_eq!(
        code.decode(&[0, 0, 1, 1]).unwrap(),
        (vec![0; 4], vec![2, 3])
    );
}

#[test]
fn validates_field_goppa_locators_and_words() {
    assert!(LgCode::new(0b101, vec![1, 1], vec![vec![0, 1]]).is_err());
    assert!(LgCode::new(0b111, vec![1, 0, 1], vec![vec![0, 1]]).is_err());
    assert!(LgCode::new(0b111, vec![0, 1], vec![vec![0, 1]]).is_err());
    assert!(LgCode::new(0b111, vec![0, 1], vec![vec![1, 0, 1]]).is_err());
    assert!(LgCode::new(0b111, vec![0, 1], vec![vec![1, 1], vec![1, 1, 0]]).is_err());
    assert!(LgCode::new(0b111, vec![0, 1], vec![vec![4, 1]]).is_err());
    assert!(matches!(
        example().decode(&[0; 5]),
        Err(LgError::InvalidInput(_))
    ));
    assert!(matches!(
        example().encode(&[1, 2]),
        Err(LgError::InvalidInput(_))
    ));
}
