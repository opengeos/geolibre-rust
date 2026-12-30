//! Shared timestamp parsing for the tools that take a `time_field`.
//!
//! A numeric field is used as it is; a string is read as ISO-8601. A UTC offset
//! is applied, so timestamps written in different zones compare correctly, and a
//! timestamp without one is taken as UTC.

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

/// Parses an ISO-8601 date/datetime to seconds since the Unix epoch. See
/// [`parse_iso8601_zoned`] for the accepted forms.
pub(crate) fn parse_iso8601_seconds(s: &str) -> Option<f64> {
    parse_iso8601_zoned(s).map(|(secs, _)| secs)
}

/// Minimal ISO-8601 parser: `YYYY-MM-DD` with an optional `THH:MM[:SS[.fff]]`,
/// followed by an optional zone (see [`parse_zone`]). Fractions of a second are
/// dropped. Returns UTC seconds since the epoch, and the UTC offset in seconds
/// when the string states one.
///
/// A zone or time that cannot be read makes the whole timestamp invalid:
/// dropping it would silently shift the time.
pub(crate) fn parse_iso8601_zoned(s: &str) -> Option<(f64, Option<i64>)> {
    let s = s.trim();
    let bytes = s.as_bytes();
    if bytes.len() < 10 || bytes[4] != b'-' || bytes[7] != b'-' {
        return None;
    }
    let year: i64 = s.get(0..4)?.parse().ok()?;
    let month = two_digits(s, 5)?;
    let day = two_digits(s, 8)?;
    if !(1..=12).contains(&month) || !(1..=31).contains(&day) {
        return None;
    }
    let (mut hh, mut mm, mut ss) = (0i64, 0i64, 0i64);
    let offset;
    if has_time_of_day(bytes) {
        hh = two_digits(s, 11)?;
        mm = two_digits(s, 14)?;
        let zone = if seconds_omitted(bytes) {
            s.get(16..)?
        } else {
            ss = two_digits(s, 17)?;
            skip_fraction(s.get(19..)?)?
        };
        // 24:00:00 is midnight at the end of the day; 60 is a leap second.
        if (hh > 23 && (hh, mm, ss) != (24, 0, 0)) || mm > 59 || ss > 60 {
            return None;
        }
        offset = parse_zone(zone)?;
    } else {
        offset = parse_zone(s.get(10..)?)?;
    }
    let days = days_from_civil(year, month, day);
    let secs = days * 86400 + hh * 3600 + mm * 60 + ss - offset.unwrap_or(0);
    Some((secs as f64, offset))
}

/// The two ASCII digits at byte `at`, as a number.
fn two_digits(s: &str, at: usize) -> Option<i64> {
    let d = s.get(at..at + 2)?;
    if !d.bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    d.parse().ok()
}

/// Drops a leading fraction of a second (`.250` or `,250`).
fn skip_fraction(s: &str) -> Option<&str> {
    let Some(rest) = s.strip_prefix(['.', ',']) else {
        return Some(s);
    };
    let zone = rest.trim_start_matches(|c: char| c.is_ascii_digit());
    (zone.len() < rest.len()).then_some(zone)
}

/// Parses what follows the time of day: nothing (`Some(None)`), `Z`, `UTC` or
/// `GMT`, or an offset written `+HH:MM`, `+HHMM` or `+HH` (either sign). Spaces
/// before it are allowed. Returns `None` for anything else.
fn parse_zone(s: &str) -> Option<Option<i64>> {
    let s = s.trim_start();
    if s.is_empty() {
        return Some(None);
    }
    if ["Z", "UTC", "GMT"]
        .iter()
        .any(|z| s.eq_ignore_ascii_case(z))
    {
        return Some(Some(0));
    }
    let sign = match s.as_bytes()[0] {
        b'+' => 1,
        b'-' => -1,
        _ => return None,
    };
    let hours = two_digits(s, 1)?;
    let minutes = match s.len() {
        3 => 0,
        5 => two_digits(s, 3)?,
        6 if s.as_bytes()[3] == b':' => two_digits(s, 4)?,
        _ => return None,
    };
    (hours <= 23 && minutes <= 59).then_some(Some(sign * (hours * 3600 + minutes * 60)))
}

/// True when the date is followed by at least `THH:MM` (or a space and `HH:MM`).
fn has_time_of_day(bytes: &[u8]) -> bool {
    matches!(bytes.get(10), Some(b'T' | b't' | b' '))
        && (bytes.len() >= 19 || (bytes.len() >= 16 && bytes[13] == b':'))
}

/// True for a time written as `HH:MM`, which ISO-8601 allows: the string ends
/// after the minutes, or goes on to a zone rather than to `:SS`.
fn seconds_omitted(bytes: &[u8]) -> bool {
    bytes.get(13) == Some(&b':') && bytes.get(16) != Some(&b':')
}

/// Days from 1970-01-01 to the given civil date (Howard Hinnant's algorithm).
pub(crate) fn days_from_civil(y: i64, m: i64, d: i64) -> i64 {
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
            "2024-05-01t14:30z",
            "2024-05-01T14:30UTC",
            "2024-05-01T14:30GMT",
            "2024-05-01T14:30 UTC",
            "2024-05-01T16:30+02:00",
            "2024-05-01T09:30-05:00",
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
            ("2024-05-01T24:00:00", Some(1_714_608_000.0)),
            ("2024-05-01Z", Some(1_714_521_600.0)),
            ("2024-05-01+02:00", Some(1_714_514_400.0)),
            ("2024-05-01 02:30 PM", None),
            ("2024-05-01T1x:30:00", None),
            ("not-a-date", None),
        ] {
            assert_eq!(parse_iso8601_seconds(s), t, "{s}");
        }
    }

    #[test]
    fn one_instant_parses_the_same_in_every_zone() {
        // 2024-05-01T14:30:15Z.
        for s in [
            "2024-05-01T14:30:15Z",
            "2024-05-01T14:30:15",
            "2024-05-01T14:30:15 UTC",
            "2024-05-01T16:30:15+02:00",
            "2024-05-01T16:30:15+0200",
            "2024-05-01 16:30:15+02",
            "2024-05-01 16:30:15 +0200",
            "2024-05-01T09:30:15-05:00",
            "2024-05-01T09:30:15.250-05:00",
            "2024-05-01T20:00:15.250+05:30",
            // The offset moves the date as well.
            "2024-05-02T00:30:15+10:00",
        ] {
            assert_eq!(parse_iso8601_seconds(s), Some(1_714_573_815.0), "{s}");
        }
    }

    #[test]
    fn the_stated_offset_is_reported() {
        for (s, offset) in [
            ("2024-05-01", None),
            ("2024-05-01T14:30:15", None),
            ("2024-05-01T14:30:15Z", Some(0)),
            ("2024-05-01T14:30+05:30", Some(19_800)),
            ("2024-05-01T14:30-0500", Some(-18_000)),
        ] {
            assert_eq!(parse_iso8601_zoned(s).unwrap().1, offset, "{s}");
        }
    }

    #[test]
    fn unreadable_zones_and_out_of_range_values_are_invalid() {
        for s in [
            "2024-05-01T14:30:15 EST",
            "2024-05-01T14:30EST",
            "2024-05-01 EST",
            "2024-05-01garbage",
            "2024-05-01T14",
            "2024-05-01T14:3",
            "2024-05-01T143000",
            "2024-05-01T14:30.5",
            "2024-05-01T02:30:15 PM",
            "2024-05-01T14:30:15+2",
            "2024-05-01T14:30:15+02:0",
            "2024-05-01T14:30:15+02:60",
            "2024-05-01T14:30:15+24:00",
            "2024-05-01T14:30:15+\u{e9}1",
            "2024-05-01T14:30:15.Z",
            "2024-13-01",
            "2024-05-32",
            "2024-05-01T24:30",
            "2024-05-01T14:60",
        ] {
            assert_eq!(parse_iso8601_seconds(s), None, "{s}");
        }
    }
}
