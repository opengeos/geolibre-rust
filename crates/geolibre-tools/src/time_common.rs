//! Shared timestamp parsing for the tools that take a `time_field`.
//!
//! A numeric field is used as it is; a string is read as ISO-8601. Most tools
//! used to carry private copies of this parser, so the canonical version lives
//! here. `forest_based_forecast` and `interpolate_from_spatiotemporal_points`
//! keep their own, stricter parsers.

use wbvector::FieldValue;

/// Parses a field value as a time coordinate: a numeric field is used directly;
/// a string is parsed as an ISO-8601 date/datetime and returned as seconds since
/// the Unix epoch.
pub(crate) fn parse_time_value(fv: &FieldValue) -> Option<f64> {
    if let Some(n) = fv.as_f64() {
        return Some(n);
    }
    fv.as_str().and_then(parse_iso8601_seconds)
}

/// Minimal ISO-8601 parser: `YYYY-MM-DD` with an optional `THH:MM[:SS]` and a
/// trailing `Z` or offset (offset ignored). Returns seconds since the epoch.
pub(crate) fn parse_iso8601_seconds(s: &str) -> Option<f64> {
    let s = s.trim();
    let bytes = s.as_bytes();
    if bytes.len() < 10 {
        return None;
    }
    let year: i64 = s.get(0..4)?.parse().ok()?;
    if bytes[4] != b'-' {
        return None;
    }
    let month: i64 = s.get(5..7)?.parse().ok()?;
    if bytes[7] != b'-' {
        return None;
    }
    let day: i64 = s.get(8..10)?.parse().ok()?;
    let (mut hh, mut mm, mut ss) = (0i64, 0i64, 0i64);
    if has_time_of_day(bytes) {
        hh = s.get(11..13)?.parse().ok()?;
        mm = s.get(14..16)?.parse().ok()?;
        if !seconds_omitted(bytes) {
            ss = s.get(17..19)?.parse().ok()?;
        }
    }
    let days = days_from_civil(year, month, day);
    Some((days * 86400 + hh * 3600 + mm * 60 + ss) as f64)
}

/// True when the date is followed by at least `THH:MM` (or a space and `HH:MM`).
pub(crate) fn has_time_of_day(bytes: &[u8]) -> bool {
    matches!(bytes.get(10), Some(b'T' | b' '))
        && (bytes.len() >= 19 || (bytes.len() >= 16 && bytes[13] == b':'))
}

/// True for a time written as `HH:MM`, which ISO-8601 allows: the string ends
/// after the minutes, or goes straight on to `Z` or an offset.
pub(crate) fn seconds_omitted(bytes: &[u8]) -> bool {
    bytes.get(13) == Some(&b':') && matches!(bytes.get(16), None | Some(b'Z' | b'z' | b'+' | b'-'))
}

/// Days from 1970-01-01 to the given civil date (Howard Hinnant's algorithm).
fn days_from_civil(y: i64, m: i64, d: i64) -> i64 {
    let y = if m <= 2 { y - 1 } else { y };
    let era = if y >= 0 { y } else { y - 399 } / 400;
    let yoe = y - era * 400;
    let doy = (153 * (if m > 2 { m - 3 } else { m + 9 }) + 2) / 5 + d - 1;
    let doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;
    era * 146097 + doe - 719468
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_time_without_seconds_keeps_its_hours_and_minutes() {
        // 2024-05-01T00:00:00Z = 1714521600.
        let t = Some(1_714_521_600.0 + 14.0 * 3600.0 + 30.0 * 60.0);
        for s in [
            "2024-05-01T14:30",
            "2024-05-01 14:30",
            "2024-05-01T14:30Z",
            "2024-05-01T14:30+02:00",
            "2024-05-01T14:30-05:00",
            "2024-05-01T14:30:00",
        ] {
            assert_eq!(parse_iso8601_seconds(s), t, "{s}");
        }
    }

    #[test]
    fn dates_and_full_timestamps_parse_as_before() {
        for (s, t) in [
            ("1970-01-01", Some(0.0)),
            ("1970-01-01T23:59:00", Some(86_340.0)),
            ("1969-12-31T23:59:00", Some(-60.0)),
            ("2024-05-01", Some(1_714_521_600.0)),
            ("2024-05-01T14:30:15.250Z", Some(1_714_573_815.0)),
            ("2024-05-01T14:30:15+02:00", Some(1_714_573_815.0)),
            ("2024-05-01 02:30 PM", None),
            ("2024-05-01T1x:30:00", None),
            ("not-a-date", None),
        ] {
            assert_eq!(parse_iso8601_seconds(s), t, "{s}");
        }
    }
}
