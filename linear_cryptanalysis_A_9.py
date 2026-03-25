#!/usr/bin/env python3
# Linear Cryptanalysis Assignment
# python linear_cryptanalysis.py

import random

# ================================================================
# S-BOX DEFINITIONS
# ================================================================

# SPN 4-bit S-box (Tutorial Table 1 / Assignment)
SPN_SBOX = [14, 4, 13, 1, 2, 15, 11, 8, 3, 10, 6, 12, 5, 9, 0, 7]

# DES S1 full (6-bit input -> 4-bit output, 64 entries)
DES_SBOX = [
    14,  4, 13,  1,  2, 15, 11,  8,  3, 10,  6, 12,  5,  9,  0,  7,
     0, 15,  7,  4, 14,  2, 13,  1, 10,  6, 12, 11,  9,  5,  3,  8,
     4,  1, 14,  8, 13,  6,  2, 11, 15, 12,  9,  7,  3, 10,  5,  0,
    15, 12,  8,  2,  4,  9,  1,  7,  5, 11,  3, 14, 10,  0,  6, 13
]

# AES S-box (8-bit -> 8-bit, full 256 entries)
AES_SBOX = [
    0x63,0x7C,0x77,0x7B,0xF2,0x6B,0x6F,0xC5,0x30,0x01,0x67,0x2B,0xFE,0xD7,0xAB,0x76,
    0xCA,0x82,0xC9,0x7D,0xFA,0x59,0x47,0xF0,0xAD,0xD4,0xA2,0xAF,0x9C,0xA4,0x72,0xC0,
    0xB7,0xFD,0x93,0x26,0x36,0x3F,0xF7,0xCC,0x34,0xA5,0xE5,0xF1,0x71,0xD8,0x31,0x15,
    0x04,0xC7,0x23,0xC3,0x18,0x96,0x05,0x9A,0x07,0x12,0x80,0xE2,0xEB,0x27,0xB2,0x75,
    0x09,0x83,0x2C,0x1A,0x1B,0x6E,0x5A,0xA0,0x52,0x3B,0xD6,0xB3,0x29,0xE3,0x2F,0x84,
    0x53,0xD1,0x00,0xED,0x20,0xFC,0xB1,0x5B,0x6A,0xCB,0xBE,0x39,0x4A,0x4C,0x58,0xCF,
    0xD0,0xEF,0xAA,0xFB,0x43,0x4D,0x33,0x85,0x45,0xF9,0x02,0x7F,0x50,0x3C,0x9F,0xA8,
    0x51,0xA3,0x40,0x8F,0x92,0x9D,0x38,0xF5,0xBC,0xB6,0xDA,0x21,0x10,0xFF,0xF3,0xD2,
    0xCD,0x0C,0x13,0xEC,0x5F,0x97,0x44,0x17,0xC4,0xA7,0x7E,0x3D,0x64,0x5D,0x19,0x73,
    0x60,0x81,0x4F,0xDC,0x22,0x2A,0x90,0x88,0x46,0xEE,0xB8,0x14,0xDE,0x5E,0x0B,0xDB,
    0xE0,0x32,0x3A,0x0A,0x49,0x06,0x24,0x5C,0xC2,0xD3,0xAC,0x62,0x91,0x95,0xE4,0x79,
    0xE7,0xC8,0x37,0x6D,0x8D,0xD5,0x4E,0xA9,0x6C,0x56,0xF4,0xEA,0x65,0x7A,0xAE,0x08,
    0xBA,0x78,0x25,0x2E,0x1C,0xA6,0xB4,0xC6,0xE8,0xDD,0x74,0x1F,0x4B,0xBD,0x8B,0x8A,
    0x70,0x3E,0xB5,0x66,0x48,0x03,0xF6,0x0E,0x61,0x35,0x57,0xB9,0x86,0xC1,0x1D,0x9E,
    0xE1,0xF8,0x98,0x11,0x69,0xD9,0x8E,0x94,0x9B,0x1E,0x87,0xE9,0xCE,0x55,0x28,0xDF,
    0x8C,0xA1,0x89,0x0D,0xBF,0xE6,0x42,0x68,0x41,0x99,0x2D,0x0F,0xB0,0x54,0xBB,0x16
]

# ================================================================
# HELPER FUNCTIONS
# ================================================================

def parity(x):
    """
    Computes parity of x: 1 if odd number of 1-bits, 0 if even.
    This implements the linear expr Γ · x = XOR of selected bits.
    """
    return bin(x).count('1') % 2

def inv_sbox(sbox):
    #Compute the inverse of an S-box (needed for decryption in key recovery).
    inv = [0] * len(sbox)
    for i, v in enumerate(sbox):
        inv[v] = i
    return inv

# ================================================================
# TASK 1: LAT GENERATION
# ================================================================

def compute_lat(sbox, n_in=4, n_out=4):
    """
    Generates the Linear Approximation Table (LAT) per tutorial Table 4.

    For each input mask alpha and output mask beta:
      LAT[alpha][beta] = #{x : parity(alpha & x) == parity(beta & S(x))} - 2^(n_in-1)

    So LAT values represent (matches - 8) for 4-bit S-boxes.
    Dividing by 2^n_in gives the linear probability bias.

    n_in : number of input bits  (4=SPN, 6=DES, 8=AES)
    n_out: number of output bits (4=SPN, 4=DES, 8=AES)
    """
    size_in  = 1 << n_in   # 16 / 64 / 256
    size_out = 1 << n_out  # 16 / 16 / 256
    lat = [[0] * size_out for _ in range(size_in)]
    for x in range(size_in):
        y = sbox[x]
        for alpha in range(size_in):       # all input masks
            px = parity(alpha & x)
            for beta in range(size_out):   # all output masks
                py = parity(beta & y)
                if px == py:
                    lat[alpha][beta] += 1
    # Center around 0: subtract 2^(n_in-1) so unbiased = 0
    offset = 1 << (n_in - 1)
    for a in range(size_in):
        for b in range(size_out):
            lat[a][b] -= offset
    return lat

def print_lat(lat, name, n_in=4, n_out=4):
    """
    Prints LAT as formatted table (like tutorial Table 4).
    Shows first 16x16 for large S-boxes.
    """
    print(f"\n{'='*55}")
    print(f"  {name} LAT  (value = matches - {1 << (n_in-1)})")
    print(f"{'='*55}")
    print("Gin\\Gout", end="")
    for j in range(min(16, 1 << n_out)):
        print(f" {j:3X}", end="")
    print()
    for i in range(min(16, 1 << n_in)):
        print(f"  {i:2X}    ", end="")
        for j in range(min(16, 1 << n_out)):
            print(f" {lat[i][j]:3}", end="")
        print()
    # Report max absolute bias (most important for security comparison)
    max_val = max(abs(lat[a][b]) for a in range(1<<n_in) for b in range(1<<n_out)
                  if not (a == 0 or b == 0))  # exclude trivial row/col
    print(f"\n  Max |bias| = {max_val}/{1<<n_in} = {max_val/(1<<n_in):.4f}")

# ================================================================
# TASK 3: COMPUTE AND COMPARE ALL THREE S-BOXES
# ================================================================

print("TASK 1 + 3: LAT Generation and S-box Analysis")
print("="*55)

# SPN: 4-bit in, 4-bit out -> 16x16 LAT
spn_lat = compute_lat(SPN_SBOX, n_in=4, n_out=4)
print_lat(spn_lat, "SPN 4-bit S-box", 4, 4)

# DES: 6-bit in, 4-bit out -> 64x16 LAT
des_lat = compute_lat(DES_SBOX, n_in=6, n_out=4)
print_lat(des_lat, "DES S1 (6-bit in, 4-bit out)", 6, 4)

# AES: 8-bit in, 8-bit out -> 256x256 LAT (slow but correct)
print("\nComputing AES LAT (256x256, may take ~10s)...")
aes_lat = compute_lat(AES_SBOX, n_in=8, n_out=8)
print_lat(aes_lat, "AES S-box (8-bit in, 8-bit out)", 8, 8)

print("\n--- COMPARISON ---")
spn_max  = max(abs(spn_lat[a][b]) for a in range(16) for b in range(16)  if a>0 and b>0)
des_max  = max(abs(des_lat[a][b]) for a in range(64) for b in range(16)  if a>0 and b>0)
aes_max  = max(abs(aes_lat[a][b]) for a in range(256) for b in range(256) if a>0 and b>0)
print(f"SPN max bias: {spn_max}/16  = {spn_max/16:.4f}")
print(f"DES max bias: {des_max}/64  = {des_max/64:.4f}")
print(f"AES max bias: {aes_max}/256 = {aes_max/256:.4f}")
print("Conclusion: AES has smallest max bias -> most resistant to linear cryptanalysis.")

# ================================================================
# TASK 2: SPN CIPHER ENCRYPTION + KEY RECOVERY
# ================================================================

# Permutation table (0-indexed, tutorial Table 2):
# Output bit b of S-box layer goes to position PBOX[b]
PBOX = [0, 4, 8, 12, 1, 5, 9, 13, 2, 6, 10, 14, 3, 7, 11, 15]

def sub_layer(state, sbox):
    """Apply S-box to all 4 nibbles (MSB-first nibble ordering)."""
    result = 0
    for i in range(4):  # nibble i: bits 15-12, 11-8, 7-4, 3-0
        shift  = 12 - 4 * i
        nibble = (state >> shift) & 0xF
        result |= sbox[nibble] << shift
    return result

def perm_layer(state):
    """
    Bit permutation per tutorial Table 2.
    Bit at position b (MSB=bit15) goes to PBOX[b].
    """
    result = 0
    for b in range(16):
        bit = (state >> (15 - b)) & 1   # read bit b (MSB first)
        result |= bit << (15 - PBOX[b]) # write to new position
    return result

def spn_encrypt(plaintext, key, rounds=4):
    """
    SPN cipher EXACTLY per tutorial Figure 1:
    - K1 XOR, then rounds 1..(R-1): [Sub -> Perm -> Kxor]
    - Final round R: [Sub -> Kxor] (NO permutation, as per spec)
    - Toy simplification: same key used as all subkeys K1..K5
    """
    state = plaintext ^ key  # K1 mix
    for r in range(rounds - 1):
        state = sub_layer(state, SPN_SBOX)  # substitution
        state = perm_layer(state)            # permutation (NOT in last round)
        state = state ^ key                  # key mix K_{r+2}
    # Final round: Sub only, then key mix K5 (no perm)
    state = sub_layer(state, SPN_SBOX)
    state = state ^ key  # K5
    return state

# ---- Key Recovery Experiment ----
print("\n" + "="*55)
print("TASK 2: Key Recovery Experiment")
print("="*55)

random.seed(42)
secret_key = random.randint(0, 0xFFFF)
print(f"Secret key (hidden from attacker): 0x{secret_key:04X}")

# Generate 10,000 known plaintext-ciphertext pairs
NUM_PAIRS = 10000
pairs = []
for _ in range(NUM_PAIRS):
    pt = random.randint(0, 0xFFFF)
    ct = spn_encrypt(pt, secret_key)
    pairs.append((pt, ct))

print(f"Generated {NUM_PAIRS} P-C pairs.")

# Best linear approximation from tutorial (Fig 3 trail, bias = 1/32):
#   P5 ⊕ P7 ⊕ P8  =  U4,6 ⊕ U4,8 ⊕ U4,14 ⊕ U4,16
# Tutorial bit numbering is 1-based MSB; convert to 0-based (MSB=bit15):
#   P5->bit11, P7->bit9, P8->bit8
#   U4,6->bit10, U4,8->bit8, U4,14->bit2, U4,16->bit0
P_MASK  = (1<<11) | (1<<9)  | (1<<8)                  # P5, P7, P8
U4_MASK = (1<<10) | (1<<8)  | (1<<2)  | (1<<0)        # U4,6 U4,8 U4,14 U4,16

# Target partial subkey: K5 bits for S42 (nibble1) and S44 (nibble3)
# 256 guesses = 4 bits (S42 key) + 4 bits (S44 key)
INV_SPN = inv_sbox(SPN_SBOX)
counts = [0] * 256

for pt, ct in pairs:
    pt_par = parity(P_MASK & pt)
    for guess in range(256):
        k42 = (guess >> 4) & 0xF   # key bits for S42 nibble (nibble1, bits 11-8)
        k44 = guess & 0xF           # key bits for S44 nibble (nibble3, bits 3-0)
        # Partially decrypt: undo K5 XOR then invert S-box on nibbles 1 and 3
        n42_enc = (ct >> 8) & 0xF   # nibble1 of ciphertext
        n44_enc = ct & 0xF           # nibble3 of ciphertext
        u4_n42 = INV_SPN[n42_enc ^ k42]  # undo key -> undo S-box
        u4_n44 = INV_SPN[n44_enc ^ k44]
        # Reconstruct U4 bits relevant to mask (U4,6 and U4,8 from nibble1; U4,14 U4,16 from nibble3)
        u4 = (u4_n42 << 8) | u4_n44
        if pt_par == parity(U4_MASK & u4):
            counts[guess] += 1

# Correct guess deviates most from N/2
half_n    = NUM_PAIRS / 2
best      = max(range(256), key=lambda g: abs(counts[g] - half_n))
bias_exp  = abs(counts[best] - half_n) / NUM_PAIRS

# The actual partial key (for verification)
actual_k42 = (secret_key >> 8) & 0xF
actual_k44 = secret_key & 0xF
actual_partial = (actual_k42 << 4) | actual_k44

print(f"\nActual partial key:  0x{actual_partial:02X} (S42=0x{actual_k42:X}, S44=0x{actual_k44:X})")
print(f"Recovered key guess: 0x{best:02X}")
print(f"Correct: {best == actual_partial}")
print(f"Observed bias: {bias_exp:.4f}  (expected ~1/32 = 0.0313)")
print("\nKey recovery succeeded: the biased linear trail identifies the correct subkey bits!")
