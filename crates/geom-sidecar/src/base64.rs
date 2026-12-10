//! 标准 base64（RFC 4648 §4，带 `=` 填充）解码器。
//!
//! workspace 只有 serde/serde_json，不为单一用途引入外部 crate：这里自带约 40 行
//! 实现。口径从严——只接受标准字母表 `A–Z a–z 0–9 + /` 与末尾最多两个 `=`；
//! URL-safe 字母表（`-` / `_`）、空白字符、缺失填充一律报错，不做静默猜测。
//!
//! 解码失败返回人读说明，稳定错误码由调用方（`brep.chain` 的 `invalid-payload`）
//! 决定。

/// 标准 base64 解码；输入非法时返回说明性错误。
pub(crate) fn decode(input: &str) -> Result<Vec<u8>, String> {
    let bytes = input.as_bytes();
    if bytes.len() % 4 != 0 {
        return Err(format!(
            "base64 长度必须是 4 的倍数（含 `=` 填充），实际 {} 字节",
            bytes.len()
        ));
    }
    // 填充只允许出现在末尾：找到第一个 `=` 后，剩余字节必须全是 `=` 且最多 2 个。
    let body_len = match bytes.iter().position(|&byte| byte == b'=') {
        Some(index) => {
            let padding = bytes.len() - index;
            if padding > 2 || !bytes[index..].iter().all(|&byte| byte == b'=') {
                return Err(format!(
                    "base64 填充 `=` 只能出现在末尾（最多 2 个），实际从第 {index} 个字节开始"
                ));
            }
            index
        }
        None => bytes.len(),
    };
    let mut output = Vec::with_capacity(bytes.len() / 4 * 3);
    let mut accumulator = 0u32;
    let mut bits = 0u32;
    for (index, &byte) in bytes[..body_len].iter().enumerate() {
        let Some(value) = digit(byte) else {
            return Err(format!(
                "base64 第 {index} 个字节 0x{byte:02x} 不在标准字母表 A–Z/a–z/0–9/+/ 内"
            ));
        };
        accumulator = (accumulator << 6) | u32::from(value);
        bits += 6;
        if bits >= 8 {
            bits -= 8;
            output.push((accumulator >> bits) as u8);
            accumulator &= (1 << bits) - 1;
        }
    }
    Ok(output)
}

/// 把标准 base64 字母表里的一个字节映射成 6 位值。
fn digit(byte: u8) -> Option<u8> {
    match byte {
        b'A'..=b'Z' => Some(byte - b'A'),
        b'a'..=b'z' => Some(byte - b'a' + 26),
        b'0'..=b'9' => Some(byte - b'0' + 52),
        b'+' => Some(62),
        b'/' => Some(63),
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use super::decode;

    /// 测试用编码器（只为往返验证，不进入生产 API）。
    fn encode(bytes: &[u8]) -> String {
        const ALPHABET: &[u8; 64] =
            b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
        let mut output = String::with_capacity(bytes.len().div_ceil(3) * 4);
        for chunk in bytes.chunks(3) {
            let mut buffer = [0u8; 3];
            buffer[..chunk.len()].copy_from_slice(chunk);
            let value =
                (u32::from(buffer[0]) << 16) | (u32::from(buffer[1]) << 8) | u32::from(buffer[2]);
            for slot in 0..4 {
                if slot <= chunk.len() {
                    let shift = 18 - slot * 6;
                    output.push(char::from(ALPHABET[((value >> shift) & 0x3f) as usize]));
                } else {
                    output.push('=');
                }
            }
        }
        output
    }

    #[test]
    fn decode_standard_vectors_and_roundtrip() {
        // RFC 4648 §10 的标准向量（"f"…"foobar"）。
        for (encoded, expected) in [
            ("", ""),
            ("Zg==", "f"),
            ("Zm8=", "fo"),
            ("Zm9v", "foo"),
            ("Zm9vYg==", "foob"),
            ("Zm9vYmE=", "fooba"),
            ("Zm9vYmFy", "foobar"),
        ] {
            assert_eq!(
                decode(encoded),
                Ok(expected.as_bytes().to_vec()),
                "标准向量 {encoded:?}"
            );
            assert_eq!(
                encode(expected.as_bytes()),
                encoded,
                "编码器自检 {expected:?}"
            );
            assert_eq!(
                decode(&encode(expected.as_bytes())),
                Ok(expected.as_bytes().to_vec()),
                "往返 {expected:?}"
            );
        }
    }

    #[test]
    fn decode_rejects_invalid_characters() {
        for input in ["Zm9!", "Zm9v YQ=", "-_-_", "Zm9vYmFy\n"] {
            let error = decode(input).expect_err("非法字符必须报错");
            assert!(!error.is_empty(), "错误说明不能为空：{input:?}");
        }
    }

    #[test]
    fn decode_rejects_invalid_length_and_padding() {
        for input in [
            "Zg", "Zg=", "Zm9vY", "Zg===", "=Zg=", "Zg=A", "Z===", "====",
        ] {
            let error = decode(input).expect_err("非法长度/填充必须报错");
            assert!(!error.is_empty(), "错误说明不能为空：{input:?}");
        }
    }
}
