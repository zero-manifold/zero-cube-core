//! STL (ASCII + binary), OBJ, and 3MF import/export for [`MeshBody`] (`F48a`).

use zc_math::Point3;

use crate::{MeshBody, MeshError};

/// Exports `mesh` as ASCII STL.
#[must_use]
pub fn to_stl_ascii(mesh: &MeshBody, name: &str) -> String {
    let mut out = format!("solid {name}\n");
    for &[ia, ib, ic] in &mesh.triangles {
        let a = mesh.vertices[ia as usize];
        let b = mesh.vertices[ib as usize];
        let c = mesh.vertices[ic as usize];
        let n = crate::triangle_normal(a, b, c);
        out.push_str(&format!(
            "  facet normal {:.6} {:.6} {:.6}\n    outer loop\n      vertex {:.6} {:.6} {:.6}\n      vertex {:.6} {:.6} {:.6}\n      vertex {:.6} {:.6} {:.6}\n    endloop\n  endfacet\n",
            n.x, n.y, n.z, a.x, a.y, a.z, b.x, b.y, b.z, c.x, c.y, c.z
        ));
    }
    out.push_str(&format!("endsolid {name}\n"));
    out
}

/// Exports `mesh` as binary STL.
#[must_use]
pub fn to_stl_binary(mesh: &MeshBody) -> Vec<u8> {
    let tri_count = mesh.triangles.len() as u32;
    let mut bytes = Vec::with_capacity(84 + mesh.triangles.len() * 50);
    let mut header = [0_u8; 80];
    let tag = b"ZeroCubeCAD zc-mesh binary STL";
    header[..tag.len()].copy_from_slice(tag);
    bytes.extend_from_slice(&header);
    bytes.extend_from_slice(&tri_count.to_le_bytes());

    for &[ia, ib, ic] in &mesh.triangles {
        let a = mesh.vertices[ia as usize];
        let b = mesh.vertices[ib as usize];
        let c = mesh.vertices[ic as usize];
        let n = crate::triangle_normal(a, b, c);
        for v in [
            n.x as f32, n.y as f32, n.z as f32, a.x as f32, a.y as f32, a.z as f32, b.x as f32,
            b.y as f32, b.z as f32, c.x as f32, c.y as f32, c.z as f32,
        ] {
            bytes.extend_from_slice(&v.to_le_bytes());
        }
        bytes.extend_from_slice(&0_u16.to_le_bytes());
    }
    bytes
}

/// Imports an ASCII or binary STL buffer.
pub fn from_stl(bytes: &[u8]) -> Result<MeshBody, MeshError> {
    if bytes.len() >= 84 {
        let count = u32::from_le_bytes([bytes[80], bytes[81], bytes[82], bytes[83]]) as usize;
        if 84 + count.saturating_mul(50) == bytes.len() && !bytes.starts_with(b"solid ") {
            return from_stl_binary(bytes);
        }
    }
    let text =
        std::str::from_utf8(bytes).map_err(|_| MeshError::InvalidFormat("invalid UTF-8 STL"))?;
    from_stl_ascii(text)
}

fn from_stl_binary(bytes: &[u8]) -> Result<MeshBody, MeshError> {
    if bytes.len() < 84 {
        return Err(MeshError::InvalidFormat("truncated binary STL"));
    }
    let count = u32::from_le_bytes([bytes[80], bytes[81], bytes[82], bytes[83]]) as usize;
    if bytes.len() < 84 + count * 50 {
        return Err(MeshError::InvalidFormat("binary STL length mismatch"));
    }
    let mut vertices = Vec::with_capacity(count * 3);
    let mut triangles = Vec::with_capacity(count);
    for i in 0..count {
        let off = 84 + i * 50 + 12; // skip normal
        let mut pts = [Point3::new(0.0, 0.0, 0.0); 3];
        for (k, pt) in pts.iter_mut().enumerate() {
            let p_off = off + k * 12;
            let x = f32::from_le_bytes([
                bytes[p_off],
                bytes[p_off + 1],
                bytes[p_off + 2],
                bytes[p_off + 3],
            ]) as f64;
            let y = f32::from_le_bytes([
                bytes[p_off + 4],
                bytes[p_off + 5],
                bytes[p_off + 6],
                bytes[p_off + 7],
            ]) as f64;
            let z = f32::from_le_bytes([
                bytes[p_off + 8],
                bytes[p_off + 9],
                bytes[p_off + 10],
                bytes[p_off + 11],
            ]) as f64;
            *pt = Point3::new(x, y, z);
        }
        let base = vertices.len() as u32;
        vertices.extend_from_slice(&pts);
        triangles.push([base, base + 1, base + 2]);
    }
    Ok(MeshBody {
        vertices,
        triangles,
    })
}

fn from_stl_ascii(text: &str) -> Result<MeshBody, MeshError> {
    let mut vertices = Vec::new();
    let mut triangles = Vec::new();
    let mut loop_pts: Vec<Point3> = Vec::with_capacity(3);

    for line in text.lines() {
        let trimmed = line.trim();
        if let Some(rest) = trimmed.strip_prefix("vertex ") {
            let nums: Vec<f64> = rest
                .split_whitespace()
                .filter_map(|s| s.parse::<f64>().ok())
                .collect();
            if nums.len() != 3 {
                return Err(MeshError::InvalidFormat("invalid STL vertex"));
            }
            loop_pts.push(Point3::new(nums[0], nums[1], nums[2]));
            if loop_pts.len() == 3 {
                let base = vertices.len() as u32;
                vertices.extend_from_slice(&loop_pts);
                triangles.push([base, base + 1, base + 2]);
                loop_pts.clear();
            }
        }
    }
    if triangles.is_empty() {
        return Err(MeshError::InvalidFormat("STL contains no triangles"));
    }
    Ok(MeshBody {
        vertices,
        triangles,
    })
}

/// Exports `mesh` to Wavefront OBJ text.
#[must_use]
pub fn to_obj(mesh: &MeshBody) -> String {
    let mut out = String::from("# ZeroCubeCAD zc-mesh OBJ\n");
    for v in &mesh.vertices {
        out.push_str(&format!("v {:.6} {:.6} {:.6}\n", v.x, v.y, v.z));
    }
    for &[a, b, c] in &mesh.triangles {
        out.push_str(&format!("f {} {} {}\n", a + 1, b + 1, c + 1));
    }
    out
}

/// Imports a Wavefront OBJ string (triangles and quads).
pub fn from_obj(text: &str) -> Result<MeshBody, MeshError> {
    let mut vertices = Vec::new();
    let mut triangles = Vec::new();

    for line in text.lines() {
        let trimmed = line.trim();
        if let Some(rest) = trimmed.strip_prefix("v ") {
            let nums: Vec<f64> = rest
                .split_whitespace()
                .filter_map(|s| s.parse::<f64>().ok())
                .collect();
            if nums.len() < 3 {
                return Err(MeshError::InvalidFormat("invalid OBJ vertex"));
            }
            vertices.push(Point3::new(nums[0], nums[1], nums[2]));
        } else if let Some(rest) = trimmed.strip_prefix("f ") {
            let idx: Vec<u32> = rest
                .split_whitespace()
                .filter_map(|tok| tok.split('/').next()?.parse::<i64>().ok())
                .filter_map(|i| if i > 0 { Some((i - 1) as u32) } else { None })
                .collect();
            if idx.len() >= 3 {
                for k in 1..(idx.len() - 1) {
                    let tri = [idx[0], idx[k], idx[k + 1]];
                    if tri.iter().any(|&v| v as usize >= vertices.len()) {
                        return Err(MeshError::InvalidFormat("OBJ face index out of bounds"));
                    }
                    triangles.push(tri);
                }
            }
        }
    }

    if triangles.is_empty() {
        return Err(MeshError::InvalidFormat("OBJ contains no faces"));
    }
    Ok(MeshBody {
        vertices,
        triangles,
    })
}

/// Exports `mesh` as a minimal standard 3MF archive (uncompressed ZIP storing `3D/3dmodel.model`).
#[must_use]
pub fn to_3mf(mesh: &MeshBody) -> Vec<u8> {
    let mut xml = String::from(
        "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n\
         <model unit=\"millimeter\" xmlns=\"http://schemas.microsoft.com/3dmanufacturing/core/2015/02\">\n\
         <resources><object id=\"1\" type=\"model\"><mesh><vertices>\n",
    );
    for v in &mesh.vertices {
        xml.push_str(&format!(
            "<vertex x=\"{:.6}\" y=\"{:.6}\" z=\"{:.6}\"/>\n",
            v.x, v.y, v.z
        ));
    }
    xml.push_str("</vertices><triangles>\n");
    for &[a, b, c] in &mesh.triangles {
        xml.push_str(&format!("<triangle v1=\"{a}\" v2=\"{b}\" v3=\"{c}\"/>\n"));
    }
    xml.push_str(
        "</triangles></mesh></object></resources>\n\
         <build><item objectid=\"1\"/></build></model>\n",
    );

    build_store_zip(&[("3D/3dmodel.model", xml.as_bytes())])
}

/// Imports a 3MF archive containing an uncompressed `3D/3dmodel.model` XML payload.
pub fn from_3mf(bytes: &[u8]) -> Result<MeshBody, MeshError> {
    let model_bytes = extract_store_zip_entry(bytes, "3D/3dmodel.model").ok_or(
        MeshError::InvalidFormat("3MF missing stored 3D/3dmodel.model"),
    )?;
    let xml = std::str::from_utf8(model_bytes)
        .map_err(|_| MeshError::InvalidFormat("invalid UTF-8 in 3MF model"))?;

    let mut vertices = Vec::new();
    let mut triangles = Vec::new();
    for line in xml.split('<') {
        let tag = line.trim();
        if tag.starts_with("vertex ") {
            let x = parse_xml_attr_f64(tag, "x")?;
            let y = parse_xml_attr_f64(tag, "y")?;
            let z = parse_xml_attr_f64(tag, "z")?;
            vertices.push(Point3::new(x, y, z));
        } else if tag.starts_with("triangle ") {
            let v1 = parse_xml_attr_u32(tag, "v1")?;
            let v2 = parse_xml_attr_u32(tag, "v2")?;
            let v3 = parse_xml_attr_u32(tag, "v3")?;
            triangles.push([v1, v2, v3]);
        }
    }

    if triangles.is_empty() {
        return Err(MeshError::InvalidFormat("3MF contains no triangles"));
    }
    Ok(MeshBody {
        vertices,
        triangles,
    })
}

fn parse_xml_attr_f64(tag: &str, name: &str) -> Result<f64, MeshError> {
    let pat = format!("{name}=\"");
    let start = tag
        .find(&pat)
        .ok_or(MeshError::InvalidFormat("missing XML vertex attr"))?
        + pat.len();
    let end = tag[start..]
        .find('"')
        .ok_or(MeshError::InvalidFormat("unterminated XML attr"))?
        + start;
    tag[start..end]
        .parse::<f64>()
        .map_err(|_| MeshError::InvalidFormat("invalid XML float"))
}

fn parse_xml_attr_u32(tag: &str, name: &str) -> Result<u32, MeshError> {
    let pat = format!("{name}=\"");
    let start = tag
        .find(&pat)
        .ok_or(MeshError::InvalidFormat("missing XML triangle attr"))?
        + pat.len();
    let end = tag[start..]
        .find('"')
        .ok_or(MeshError::InvalidFormat("unterminated XML attr"))?
        + start;
    tag[start..end]
        .parse::<u32>()
        .map_err(|_| MeshError::InvalidFormat("invalid XML u32"))
}

fn crc32_ieee(data: &[u8]) -> u32 {
    let mut crc = 0xFFFF_FFFF_u32;
    for &b in data {
        crc ^= b as u32;
        for _ in 0..8 {
            let mask = (crc & 1).wrapping_neg();
            crc = (crc >> 1) ^ (0xEDB8_8320 & mask);
        }
    }
    !crc
}

fn build_store_zip(entries: &[(&str, &[u8])]) -> Vec<u8> {
    let mut out = Vec::new();
    let mut central = Vec::new();

    for &(name, data) in entries {
        let local_offset = out.len() as u32;
        let name_bytes = name.as_bytes();
        let crc = crc32_ieee(data);
        let size = data.len() as u32;

        // Local file header
        out.extend_from_slice(&0x0403_4b50_u32.to_le_bytes());
        out.extend_from_slice(&20_u16.to_le_bytes()); // version needed
        out.extend_from_slice(&0_u16.to_le_bytes()); // flags
        out.extend_from_slice(&0_u16.to_le_bytes()); // STORE
        out.extend_from_slice(&0_u16.to_le_bytes()); // mod time
        out.extend_from_slice(&0_u16.to_le_bytes()); // mod date
        out.extend_from_slice(&crc.to_le_bytes());
        out.extend_from_slice(&size.to_le_bytes());
        out.extend_from_slice(&size.to_le_bytes());
        out.extend_from_slice(&(name_bytes.len() as u16).to_le_bytes());
        out.extend_from_slice(&0_u16.to_le_bytes()); // extra len
        out.extend_from_slice(name_bytes);
        out.extend_from_slice(data);

        // Central directory header
        central.extend_from_slice(&0x0201_4b50_u32.to_le_bytes());
        central.extend_from_slice(&20_u16.to_le_bytes());
        central.extend_from_slice(&20_u16.to_le_bytes());
        central.extend_from_slice(&0_u16.to_le_bytes());
        central.extend_from_slice(&0_u16.to_le_bytes());
        central.extend_from_slice(&0_u16.to_le_bytes());
        central.extend_from_slice(&0_u16.to_le_bytes());
        central.extend_from_slice(&crc.to_le_bytes());
        central.extend_from_slice(&size.to_le_bytes());
        central.extend_from_slice(&size.to_le_bytes());
        central.extend_from_slice(&(name_bytes.len() as u16).to_le_bytes());
        central.extend_from_slice(&0_u16.to_le_bytes());
        central.extend_from_slice(&0_u16.to_le_bytes());
        central.extend_from_slice(&0_u16.to_le_bytes());
        central.extend_from_slice(&0_u16.to_le_bytes());
        central.extend_from_slice(&0_u32.to_le_bytes());
        central.extend_from_slice(&local_offset.to_le_bytes());
        central.extend_from_slice(name_bytes);
    }

    let cd_offset = out.len() as u32;
    let cd_size = central.len() as u32;
    out.extend_from_slice(&central);

    // End of central directory
    out.extend_from_slice(&0x0605_4b50_u32.to_le_bytes());
    out.extend_from_slice(&0_u16.to_le_bytes());
    out.extend_from_slice(&0_u16.to_le_bytes());
    out.extend_from_slice(&(entries.len() as u16).to_le_bytes());
    out.extend_from_slice(&(entries.len() as u16).to_le_bytes());
    out.extend_from_slice(&cd_size.to_le_bytes());
    out.extend_from_slice(&cd_offset.to_le_bytes());
    out.extend_from_slice(&0_u16.to_le_bytes());
    out
}

fn extract_store_zip_entry<'a>(bytes: &'a [u8], target_name: &str) -> Option<&'a [u8]> {
    let mut pos = 0usize;
    while pos + 30 <= bytes.len() {
        let sig = u32::from_le_bytes([bytes[pos], bytes[pos + 1], bytes[pos + 2], bytes[pos + 3]]);
        if sig != 0x0403_4b50 {
            break;
        }
        let method = u16::from_le_bytes([bytes[pos + 8], bytes[pos + 9]]);
        let comp_size = u32::from_le_bytes([
            bytes[pos + 18],
            bytes[pos + 19],
            bytes[pos + 20],
            bytes[pos + 21],
        ]) as usize;
        let name_len = u16::from_le_bytes([bytes[pos + 26], bytes[pos + 27]]) as usize;
        let extra_len = u16::from_le_bytes([bytes[pos + 28], bytes[pos + 29]]) as usize;
        let name_start = pos + 30;
        let data_start = name_start + name_len + extra_len;
        let data_end = data_start + comp_size;
        if data_end > bytes.len() {
            return None;
        }
        let name = std::str::from_utf8(&bytes[name_start..name_start + name_len]).ok()?;
        if name == target_name && method == 0 {
            return Some(&bytes[data_start..data_end]);
        }
        pos = data_end;
    }
    None
}
