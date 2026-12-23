//! Row-wise parallel evaluation with the errors of a sequential loop.
use crate::errors::DeseqError;
use rayon::prelude::*;

/// `f(0), f(1), ..., f(rows - 1)` in order, or the error of the lowest failing
/// row. Rows are independent, so the values do not depend on the workers.
///
/// Values are written in place: collecting `Result`s would leave the returned
/// vector in a buffer sized for errors.
pub(crate) fn try_map_rows<T: Clone + Default + Send>(
    rows: usize,
    f: impl Fn(usize) -> Result<T, DeseqError> + Sync,
) -> Result<Vec<T>, DeseqError> {
    let mut values = vec![T::default(); rows];
    let first_error = values
        .par_iter_mut()
        .enumerate()
        .find_map_first(|(row, value)| f(row).map(|result| *value = result).err());
    match first_error {
        Some(error) => Err(error),
        None => Ok(values),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rows_keep_their_order_and_the_lowest_error_wins() {
        assert_eq!(
            try_map_rows(1000, |row| Ok(row * row)).unwrap(),
            (0..1000).map(|row| row * row).collect::<Vec<_>>()
        );
        assert!(try_map_rows(0, Ok).unwrap().is_empty());
        assert_eq!(try_map_rows(1000, Ok).unwrap().capacity(), 1000);
        for _ in 0..50 {
            let error = try_map_rows(1000, |row| {
                if row % 97 == 41 {
                    Err(DeseqError::InvalidOptions {
                        reason: row.to_string(),
                    })
                } else {
                    Ok(row)
                }
            });
            assert!(matches!(error, Err(DeseqError::InvalidOptions { reason }) if reason == "41"));
        }
    }
}
