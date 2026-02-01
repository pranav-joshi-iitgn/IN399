### Schema for dataset

```sql
id int not null -- multiple rows for same id, but one id has only one vol value
start.date date not null -- Month/Day/Year format
start.date.flat date -- Month/Day/Year format
rooms int -- null when vol is 1
water float
total.bill float not null -- bill.vol + bill.fix
price float not null -- price of water per unit to compute bill.vol
bill.days int not null
bill.days.flat int -- null when vol is 1
dif.dates int -- null when vol is 1
bill.vol float -- (signed) water * price. Negative when water is under some critical value. Null when vol = 1
bill.fix float -- This is the amount to be paid regardless of volume. Null when vol = 1
vol bit -- (indicator)
```

### Seasonality

![Seasonality](image.png)

### Rollout distribution

![Rollout](image-1.png)

### Tracking period distribution

![Track length](image-2.png)

The dark ones are normal people. The cluster to right is everyone who was already metered before 2010 Jan

### Billing period distribution

![Bill Days](image-3.png)

